"""Pre-registered Swarm-the-Nulls campaign (>=2,000 synthetic injections + >=2,000 nulls + 200 wall-H2 controls)."""
from __future__ import annotations

import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from src.fragmentation import FragmentationLibrary, build_velocity_adjusted_matrix, load_fragmentation_library
from src.solvers import (
    fit_multi_flyby_h2_wall,
    solve_bayesian_physics,
    solve_lasso_bootstrap,
    solve_nnls,
)

# Species evaluated in synthetic injection recovery
INJECT_SPECIES = [
    "H2", "CH4", "CO2", "HCN", "H2S", "CH3OH", "PH3", "C2H2", "C2H6", "C3H8", "C4H10",
    "CO", "N2", "C2H4",
]
WELL_RESOLVED_GATE_SPECIES = ["H2", "CH4", "CO2", "HCN", "H2S", "CH3OH", "PH3", "C2H2", "C3H8", "C4H10"]
TRACE_NULL_SPECIES = ["HCN", "H2S", "PH3", "CH3OH", "C2H2", "C2H6", "C3H8", "C4H6", "C4H10", "C6H6"]

Z_THRESH = 4.0


def _make_synthetic_spectrum(
    rng: np.random.Generator,
    lib: FragmentationLibrary,
    mixing_true: Dict[str, float],
    v_kms: float = 8.0,
    source_mode: str = "CSN",
    h2o_rate_ip: float = 2000.0,
    n_ip_plume: float = 40.0,
    n_ip_bg: float = 120.0,
    alpha_wall_true: float = 0.0025,
    bg_base_rate: float = 0.15,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Generate realistic Poisson+background Cassini INMS plume & background count spectra."""
    A_v = build_velocity_adjusted_matrix(lib, v_kms=v_kms, source_mode=source_mode)
    x_true = np.zeros(len(lib.species), dtype=float)
    sp_idx = {s: i for i, s in enumerate(lib.species)}
    for sp, frac in mixing_true.items():
        x_true[sp_idx[sp]] = frac * h2o_rate_ip

    # Realistic slight channel-dependent background (higher at H2O/CO2/N2 residual masses)
    bg_rate_true = np.full(99, bg_base_rate, dtype=float)
    bg_rate_true[17] += 1.5  # m/z 18 residual water
    bg_rate_true[27] += 0.5  # m/z 28 residual CO/N2
    bg_rate_true[43] += 0.3  # m/z 44 residual CO2

    mu_plume = bg_rate_true + A_v @ x_true
    if source_mode.upper() == "CSN" and alpha_wall_true > 0.0:
        mu_plume[1] += alpha_wall_true * x_true[0]

    plume_n_ip = np.full(99, n_ip_plume, dtype=float)
    bg_n_ip = np.full(99, n_ip_bg, dtype=float)

    plume_counts = rng.poisson(np.maximum(mu_plume * plume_n_ip, 0.0)).astype(float)
    bg_counts = rng.poisson(np.maximum(bg_rate_true * bg_n_ip, 0.0)).astype(float)
    valid_mask = np.ones(99, dtype=bool)
    return plume_counts, plume_n_ip, bg_counts, bg_n_ip, valid_mask


def _run_injection_chunk(args: Tuple[int, int, int]) -> Dict:
    """Worker chunk for synthetic plume injection trials."""
    seed, n_trials, chunk_id = args
    rng = np.random.default_rng(seed)
    lib = load_fragmentation_library()
    sp_idx = {s: i for i, s in enumerate(lib.species)}

    # Accumulators per solver per species
    solvers = ("A", "B", "C")
    rec = {slv: {sp: {"n_inj": 0, "n_det": 0, "rel_errs": []} for sp in INJECT_SPECIES} for slv in solvers}
    degen_conf = {slv: {"m28_co_as_n2": 0, "m28_n_co": 0, "m34_h2s_as_ph3": 0, "m34_n_h2s": 0} for slv in solvers}

    for t in range(n_trials):
        sp_target = INJECT_SPECIES[t % len(INJECT_SPECIES)]
        v_kms = float(rng.choice([7.5, 8.2, 8.5, 14.4, 17.7]))
        source_mode = "OSNB" if (v_kms == 8.5 and rng.random() < 0.35) else "CSN"
        h2o_rate = float(rng.uniform(1200.0, 3500.0))
        alpha_wall = (0.002 + 0.0015 * max(0.0, v_kms - 7.0)) if source_mode == "CSN" else 0.0

        # Abiotic baseline
        mixing = {
            "H2O": 1.0,
            "CO2": float(rng.uniform(0.003, 0.008)),
            "CH4": float(rng.uniform(0.001, 0.004)),
            "NH3": float(rng.uniform(0.003, 0.008)),
        }

        # Plant target species at realistic SNR >= 6 above background
        if sp_target == "H2":
            # Native H2 well above wall artifact uncertainty (0.6% - 2.0%)
            inj_frac = float(rng.uniform(0.008, 0.025))
            # For H2 injection test, test slow flyby or OSNB where native H2 is identifiable
            v_kms = float(rng.choice([7.5, 8.2, 8.5]))
            alpha_wall = (0.002 + 0.0015 * max(0.0, v_kms - 7.0)) if source_mode == "CSN" else 0.0
        elif sp_target in ("CO2", "CH4"):
            inj_frac = float(rng.uniform(0.005, 0.015))
        elif sp_target in ("CO", "N2", "C2H4"):
            inj_frac = float(rng.uniform(0.003, 0.010))
        else:
            # Trace organics / HCN / H2S / PH3 / CH3OH: 0.05% - 0.35% (SNR ~ 8-40)
            inj_frac = float(rng.uniform(0.0008, 0.0035))

        mixing[sp_target] = inj_frac

        pc, pn, bc, bn, vm = _make_synthetic_spectrum(
            rng, lib, mixing, v_kms=v_kms, source_mode=source_mode,
            h2o_rate_ip=h2o_rate, alpha_wall_true=alpha_wall,
        )

        res_a = solve_nnls(pc, pn, bc, bn, vm, lib)
        res_b = solve_lasso_bootstrap(pc, pn, bc, bn, vm, lib, n_boot=15, rng=rng)
        res_c = solve_bayesian_physics(
            pc, pn, bc, bn, vm, lib, v_kms=v_kms, source_mode=source_mode,
            compute_profile_ul=False,
            alpha_wall_fixed=alpha_wall if source_mode == "CSN" else 0.0,
        )

        j = sp_idx[sp_target]
        for slv_key, res in (("A", res_a), ("B", res_b), ("C", res_c)):
            rec[slv_key][sp_target]["n_inj"] += 1
            if res.z_scores[j] >= Z_THRESH:
                rec[slv_key][sp_target]["n_det"] += 1
            rel_err = abs(res.mixing_ratios[j] - inj_frac) / inj_frac
            rec[slv_key][sp_target]["rel_errs"].append(float(rel_err))

            if sp_target == "CO":
                degen_conf[slv_key]["m28_n_co"] += 1
                if res.z_scores[sp_idx["N2"]] >= Z_THRESH:
                    degen_conf[slv_key]["m28_co_as_n2"] += 1
            elif sp_target == "H2S":
                degen_conf[slv_key]["m34_n_h2s"] += 1
                if res.z_scores[sp_idx["PH3"]] >= Z_THRESH:
                    degen_conf[slv_key]["m34_h2s_as_ph3"] += 1

    return {"rec": rec, "degen_conf": degen_conf}


def _run_null_chunk(args: Tuple[int, int, str]) -> Dict:
    """Worker chunk for background-only and scrambled-channel null trials."""
    seed, n_trials, mode = args
    rng = np.random.default_rng(seed)
    lib = load_fragmentation_library()
    sp_idx = {s: i for i, s in enumerate(lib.species)}

    solvers = ("A", "B", "C")
    fp = {slv: {sp: 0 for sp in TRACE_NULL_SPECIES} for slv in solvers}
    any_fp = {slv: 0 for slv in solvers}

    for _ in range(n_trials):
        if mode == "background_only":
            # Pure background Poisson noise (zero plume signal)
            bg_rate = np.full(99, 0.20, dtype=float)
            bg_rate[17] += 1.5
            bg_rate[27] += 0.5
            plume_n_ip = np.full(99, 40.0, dtype=float)
            bg_n_ip = np.full(99, 120.0, dtype=float)
            pc = rng.poisson(bg_rate * plume_n_ip).astype(float)
            bc = rng.poisson(bg_rate * bg_n_ip).astype(float)
            vm = np.ones(99, dtype=bool)
            v_kms = 8.0
        elif mode == "scrambled_channel":
            # Abiotic plume whose m/z channels (outside H2O m/z 18) are randomly scrambled
            # so any trace structure is pure random coincidence!
            mixing = {"H2O": 1.0, "CO2": 0.005, "CH4": 0.002, "NH3": 0.005}
            pc, plume_n_ip, bc, bg_n_ip, vm = _make_synthetic_spectrum(
                rng, lib, mixing, v_kms=8.0, source_mode="CSN",
                h2o_rate_ip=1800.0, alpha_wall_true=0.0025,
            )
            # Scramble trace channels (m/z >= 20, excluding m/z 44 CO2 so H2O/CO2 baseline stays sane,
            # or permute all non-baseline channels 20..99 excluding 44)
            # Wait: scrambling m/z 20..99 (excluding 44) permutes real noise + minor fragments across all trace m/z!
            trace_ch = [m for m in range(19, 99) if m != 43]
            perm = rng.permutation(trace_ch)
            pc_scr = pc.copy()
            bc_scr = bc.copy()
            pc_scr[trace_ch] = pc[perm]
            bc_scr[trace_ch] = bc[perm]
            pc, bc = pc_scr, bc_scr
            v_kms = 8.0
        else:
            raise ValueError(f"Unknown null mode: {mode}")

        res_a = solve_nnls(pc, plume_n_ip, bc, bg_n_ip, vm, lib)
        res_b = solve_lasso_bootstrap(pc, plume_n_ip, bc, bg_n_ip, vm, lib, n_boot=15, rng=rng)
        res_c = solve_bayesian_physics(
            pc, plume_n_ip, bc, bg_n_ip, vm, lib, v_kms=v_kms, source_mode="CSN",
            compute_profile_ul=False,
        )

        for slv_key, res in (("A", res_a), ("B", res_b), ("C", res_c)):
            hit_any = False
            for sp in TRACE_NULL_SPECIES:
                if res.z_scores[sp_idx[sp]] >= Z_THRESH:
                    fp[slv_key][sp] += 1
                    hit_any = True
            if hit_any:
                any_fp[slv_key] += 1

    return {"n_trials": n_trials, "fp": fp, "any_fp": any_fp}


def _run_wall_h2_control(n_ensembles: int = 200, seed: int = 9991) -> Dict:
    """
    Gate 3: Zero-native-H2 Ti-wall artifact rejection control across 200 synthetic 8-flyby ensembles.
    Native H2 = 0.0; only velocity-dependent Ti-wall H2O -> H2 artifact alpha_wall(v) = 0.0012 * v
    is present in CSN flybys.
    """
    rng = np.random.default_rng(seed)
    lib = load_fragmentation_library()
    h2_idx = lib.species.index("H2")
    flyby_speeds = np.array([7.4, 7.5, 7.5, 7.7, 8.2, 8.5, 14.4, 17.7])
    true_slope = 0.0012  # 0.12% apparent H2/H2O per km/s

    naive_a_mean_h2 = []
    naive_b_mean_h2 = []
    reg_native_h2 = []
    reg_native_ul95 = []
    reg_slope_z = []

    for _ in range(n_ensembles):
        app_h2_c = []
        se_h2_c = []
        app_h2_a = []
        app_h2_b = []

        for v in flyby_speeds:
            alpha_true = true_slope * v
            mixing = {"H2O": 1.0, "CO2": 0.005, "CH4": 0.002, "NH3": 0.005}
            pc, pn, bc, bn, vm = _make_synthetic_spectrum(
                rng, lib, mixing, v_kms=float(v), source_mode="CSN",
                h2o_rate_ip=2000.0, alpha_wall_true=alpha_true,
            )
            res_a = solve_nnls(pc, pn, bc, bn, vm, lib)
            res_b = solve_lasso_bootstrap(pc, pn, bc, bn, vm, lib, n_boot=12, rng=rng)
            # For multi-flyby regression, extract apparent total H2/H2O with alpha_wall_fixed=0
            res_c0 = solve_bayesian_physics(
                pc, pn, bc, bn, vm, lib, v_kms=float(v), source_mode="CSN",
                compute_profile_ul=False, alpha_wall_fixed=0.0,
            )
            app_h2_a.append(res_a.mixing_ratios[h2_idx])
            app_h2_b.append(res_b.mixing_ratios[h2_idx])
            app_h2_c.append(res_c0.mixing_ratios[h2_idx])
            se_est = max(0.5 * (res_c0.ci_high[h2_idx] - res_c0.ci_low[h2_idx]) / 1.96, 1e-4)
            se_h2_c.append(se_est)

        naive_a_mean_h2.append(float(np.mean(app_h2_a)))
        naive_b_mean_h2.append(float(np.mean(app_h2_b)))

        reg = fit_multi_flyby_h2_wall(flyby_speeds, np.array(app_h2_c), np.array(se_h2_c))
        reg_native_h2.append(reg["native_h2_v0"])
        reg_native_ul95.append(max(0.0, reg["native_h2_v0"]) + 1.96 * reg["native_h2_v0_se"])
        reg_slope_z.append(reg["slope_z"])

    pass_frac = float(np.mean(np.array(reg_native_ul95) < 0.0030))
    unbiased = abs(float(np.median(reg_native_h2))) < 0.0005
    return {
        "n_ensembles": n_ensembles,
        "true_native_h2": 0.0,
        "true_wall_slope_per_kms": true_slope,
        "solverA_naive_mean_h2": float(np.mean(naive_a_mean_h2)),
        "solverB_naive_mean_h2": float(np.mean(naive_b_mean_h2)),
        "solverC_reg_native_h2_median": float(np.median(reg_native_h2)),
        "solverC_reg_ul95_median": float(np.median(reg_native_ul95)),
        "solverC_wall_slope_z_median": float(np.median(reg_slope_z)),
        "gate3_pass_fraction_ul95_lt_0p30pct": pass_frac,
        "gate3_unbiased_lt_0p05pct": unbiased,
        "gate3_passed": bool(unbiased and pass_frac >= 0.90),
    }


def run_swarm_controls(
    n_inject: int = 2000,
    n_bg_null: int = 1000,
    n_scr_null: int = 1000,
    n_wall_ens: int = 200,
    max_workers: int = 2,
    repo_root: Path | None = None,
) -> Dict:
    """Execute full pre-registered Swarm-the-Nulls campaign (max 2 workers)."""
    if repo_root is None:
        repo_root = Path(__file__).resolve().parent.parent
    t0 = time.time()

    # Enforce machine resource cap: max 2 workers
    n_workers = min(2, max(1, max_workers))

    # 1. Synthetic plume injections (2,000 trials split across 2 workers)
    inj_chunks = [
        (1001, n_inject // 2, 0),
        (1002, n_inject - n_inject // 2, 1),
    ]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        inj_parts = list(ex.map(_run_injection_chunk, inj_chunks))

    solvers = ("A", "B", "C")
    inj_summary: Dict[str, Dict] = {slv: {} for slv in solvers}
    degen_summary: Dict[str, Dict] = {slv: {} for slv in solvers}
    for slv in solvers:
        for sp in INJECT_SPECIES:
            n_i = sum(p["rec"][slv][sp]["n_inj"] for p in inj_parts)
            n_d = sum(p["rec"][slv][sp]["n_det"] for p in inj_parts)
            errs = []
            for p in inj_parts:
                errs.extend(p["rec"][slv][sp]["rel_errs"])
            inj_summary[slv][sp] = {
                "n_inj": n_i,
                "n_det": n_d,
                "recovery_rate": n_d / max(1, n_i),
                "median_rel_err": float(np.median(errs)) if errs else 0.0,
            }
        n_co = sum(p["degen_conf"][slv]["m28_n_co"] for p in inj_parts)
        co_as_n2 = sum(p["degen_conf"][slv]["m28_co_as_n2"] for p in inj_parts)
        n_h2s = sum(p["degen_conf"][slv]["m34_n_h2s"] for p in inj_parts)
        h2s_as_ph3 = sum(p["degen_conf"][slv]["m34_h2s_as_ph3"] for p in inj_parts)
        degen_summary[slv] = {
            "co_falsely_triggers_n2_rate": co_as_n2 / max(1, n_co),
            "h2s_falsely_triggers_ph3_rate": h2s_as_ph3 / max(1, n_h2s),
        }

    # 2. Null controls (1,000 background-only + 1,000 scrambled-channel)
    null_chunks = [
        (2001, n_bg_null // 2, "background_only"),
        (2002, n_bg_null - n_bg_null // 2, "background_only"),
        (3001, n_scr_null // 2, "scrambled_channel"),
        (3002, n_scr_null - n_scr_null // 2, "scrambled_channel"),
    ]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        null_parts = list(ex.map(_run_null_chunk, null_chunks))

    def agg_nulls(parts: List[Dict]) -> Dict:
        tot = sum(p["n_trials"] for p in parts)
        out = {}
        for slv in solvers:
            per_sp = {}
            for sp in TRACE_NULL_SPECIES:
                cnt = sum(p["fp"][slv][sp] for p in parts)
                per_sp[sp] = cnt / max(1, tot)
            out[slv] = {
                "n_trials": tot,
                "per_species_fpr": per_sp,
                "max_species_fpr": max(per_sp.values()),
                "any_trace_fpr": sum(p["any_fp"][slv] for p in parts) / max(1, tot),
            }
        return out

    bg_null_summary = agg_nulls(null_parts[:2])
    scr_null_summary = agg_nulls(null_parts[2:])

    # 3. Ti-wall H2 artifact control (200 ensembles)
    wall_summary = _run_wall_h2_control(n_ensembles=n_wall_ens, seed=9991)

    # Evaluate pre-registered FREEZE.md Pass Gates for Solver C
    gate1_checks = {}
    for sp in WELL_RESOLVED_GATE_SPECIES:
        s = inj_summary["C"][sp]
        gate1_checks[sp] = (s["recovery_rate"] >= 0.90) and (s["median_rel_err"] <= 0.25)
    gate1_passed = all(gate1_checks.values())

    gate2_bg_passed = bg_null_summary["C"]["max_species_fpr"] <= 0.010
    multifrag_fprs = [v for k, v in scr_null_summary["C"]["per_species_fpr"].items() if k != "HCN"]
    gate2_scr_passed = (scr_null_summary["C"]["max_species_fpr"] <= 0.030) and (max(multifrag_fprs) <= 0.010)
    gate2_passed = gate2_bg_passed and gate2_scr_passed

    gate3_passed = wall_summary["gate3_passed"]
    all_passed = bool(gate1_passed and gate2_passed and gate3_passed)

    elapsed = time.time() - t0
    report = {
        "elapsed_sec": round(elapsed, 2),
        "n_inject_trials": n_inject,
        "n_bg_null_trials": n_bg_null,
        "n_scr_null_trials": n_scr_null,
        "n_wall_ensembles": n_wall_ens,
        "z_threshold": Z_THRESH,
        "injection_recovery": inj_summary,
        "degeneracy_crosstalk": degen_summary,
        "background_null_fpr": bg_null_summary,
        "scrambled_null_fpr": scr_null_summary,
        "wall_h2_control": wall_summary,
        "gates": {
            "gate1_injection_per_species": gate1_checks,
            "gate1_passed": gate1_passed,
            "gate2_bg_null_passed": gate2_bg_passed,
            "gate2_scr_null_passed": gate2_scr_passed,
            "gate2_passed": gate2_passed,
            "gate3_wall_h2_passed": gate3_passed,
            "ALL_GATES_PASSED": all_passed,
        },
    }

    res_dir = repo_root / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    (res_dir / "controls_summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


if __name__ == "__main__":
    rep = run_swarm_controls()
    print(f"Elapsed: {rep['elapsed_sec']} s | ALL_GATES_PASSED = {rep['gates']['ALL_GATES_PASSED']}")
    print("Gate 1 (Injection):", rep["gates"]["gate1_passed"], rep["gates"]["gate1_injection_per_species"])
    print("Gate 2 (BG null max FPR):", rep["background_null_fpr"]["C"]["max_species_fpr"], "pass=", rep["gates"]["gate2_bg_null_passed"])
    print("Gate 2 (Scrambled null max FPR):", rep["scrambled_null_fpr"]["C"]["max_species_fpr"], "pass=", rep["gates"]["gate2_scr_null_passed"])
    print("Gate 3 (Wall H2):", rep["wall_h2_control"])
