"""Unblinding pipeline for public NASA PDS Cassini INMS Enceladus flyby spectra.

STRICT BLINDING GUARD: Refuses to run unless results/controls_summary.json exists
and ALL_GATES_PASSED is True!
"""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path
from typing import Dict, List

import numpy as np

from src.fragmentation import load_fragmentation_library
from src.pds_io import FLYBY_MANIFEST, download_pds_file, extract_flyby_spectra
from src.solvers import (
    fit_multi_flyby_h2_wall,
    solve_bayesian_physics,
    solve_lasso_bootstrap,
    solve_nnls,
)
from src.thermodynamics import methanogenesis_mc_summary


def run_unblind_real(repo_root: Path | None = None) -> Dict:
    if repo_root is None:
        repo_root = Path(__file__).resolve().parent.parent

    # Hard pre-registration guard
    ctrl_path = repo_root / "results" / "controls_summary.json"
    if not ctrl_path.exists():
        raise RuntimeError(f"BLINDING GUARD: {ctrl_path} not found. Run swarm_controls.py first!")
    ctrl = json.loads(ctrl_path.read_text(encoding="utf-8"))
    if not ctrl.get("gates", {}).get("ALL_GATES_PASSED", False):
        raise RuntimeError("BLINDING GUARD: Control gates did NOT pass! Refusing to unblind real data.")

    t0 = time.time()
    lib = load_fragmentation_library(repo_root)
    raw_dir = repo_root / "data" / "pds_raw"

    flyby_outputs: Dict[str, Dict] = {}
    csn_v_list: List[float] = []
    csn_app_h2_list: List[float] = []
    csn_app_h2_se_list: List[float] = []
    csn_flyby_names: List[str] = []

    h2_idx = lib.species.index("H2")
    co2_idx = lib.species.index("CO2")
    ch4_idx = lib.species.index("CH4")

    for flyby, meta in FLYBY_MANIFEST.items():
        csv_paths = [download_pds_file(rel, raw_dir) for rel in meta["files"]]
        spectra_by_mode = extract_flyby_spectra(
            flyby=flyby,
            csv_paths=csv_paths,
            v_kms_fallback=meta["v_kms_nom"],
        )

        for mode, spec in sorted(spectra_by_mode.items()):
            # Require at least 20 H2O counts at m/z 18 to compute valid H2O-normalized mixing ratios
            if spec.plume_counts[17] < 20.0:
                continue
            key = f"{flyby}_{mode}"
            seed_b = 20261213 + (int(hashlib.sha256(key.encode("utf-8")).hexdigest()[:8], 16) % 100000)
            rng_b = np.random.default_rng(seed_b)

            res_a = solve_nnls(
                spec.plume_counts, spec.plume_n_ip, spec.bg_counts, spec.bg_n_ip, spec.valid_mask, lib
            )
            res_b = solve_lasso_bootstrap(
                spec.plume_counts, spec.plume_n_ip, spec.bg_counts, spec.bg_n_ip, spec.valid_mask, lib,
                n_boot=200, rng=rng_b,
            )
            res_c = solve_bayesian_physics(
                spec.plume_counts, spec.plume_n_ip, spec.bg_counts, spec.bg_n_ip, spec.valid_mask, lib,
                v_kms=spec.v_kms, source_mode=mode, compute_profile_ul=True,
            )
            # Also solve with alpha_wall_fixed=0 to measure total apparent H2/H2O for velocity regression
            res_c_nowall = solve_bayesian_physics(
                spec.plume_counts, spec.plume_n_ip, spec.bg_counts, spec.bg_n_ip, spec.valid_mask, lib,
                v_kms=spec.v_kms, source_mode=mode, compute_profile_ul=False, alpha_wall_fixed=0.0,
            )

            if mode == "CSN" and res_c_nowall.x_hat[0] > 10.0:
                csn_flyby_names.append(flyby)
                csn_v_list.append(spec.v_kms)
                app_h2 = float(res_c_nowall.mixing_ratios[h2_idx])
                se_h2 = max(
                    0.5 * float(res_c_nowall.ci_high[h2_idx] - res_c_nowall.ci_low[h2_idx]) / 1.96,
                    0.03 * max(app_h2, 1e-4),
                )
                csn_app_h2_list.append(app_h2)
                csn_app_h2_se_list.append(se_h2)

            def pack_res(r):
                return {
                    "chi2_red": round(r.chi2_red, 4),
                    "wall_h2_alpha": round(r.wall_h2_alpha, 6),
                    "h2o_rate_ip": round(float(r.x_hat[0]), 3),
                    "opt_success": bool(r.extra.get("opt_success", True)) if r.extra else True,
                    "nll_full": float(r.extra["nll_full"]) if (r.extra and "nll_full" in r.extra) else None,
                    "species": {
                        sp: {
                            "mixing_ratio": float(r.mixing_ratios[i]),
                            "z_score": float(r.z_scores[i]),
                            "ci_low": float(r.ci_low[i]),
                            "ci_high": float(r.ci_high[i]),
                        }
                        for i, sp in enumerate(r.species)
                    },
                }

            flyby_outputs[key] = {
                "flyby": flyby,
                "source_mode": mode,
                "v_kms": round(spec.v_kms, 3),
                "min_alt_km": round(spec.min_alt_km, 2) if np.isfinite(spec.min_alt_km) else None,
                "c1_c2_gain": round(spec.c1_c2_gain, 2),
                "n_c2_crossover_rows": spec.n_c2_crossover_rows,
                "n_censored_rows": spec.n_censored_rows,
                "n_valid_channels": int(spec.valid_mask.sum()),
                "total_plume_counts_mz18": float(spec.plume_counts[17]),
                "total_plume_counts_mz2": float(spec.plume_counts[1]),
                "apparent_h2_h2o_nowall": float(res_c_nowall.mixing_ratios[h2_idx]),
                "nll_nowall": float(res_c_nowall.extra["nll_full"]),
                "opt_success_nowall": bool(res_c_nowall.extra["opt_success"]),
                "SolverA_NNLS": pack_res(res_a),
                "SolverB_LASSO": pack_res(res_b),
                "SolverC_Physics": pack_res(res_c),
            }

    # Multi-flyby Ti-wall H2 velocity regression across CSN flybys
    wall_reg = {}
    if len(csn_v_list) >= 3:
        wall_reg = fit_multi_flyby_h2_wall(
            np.array(csn_v_list), np.array(csn_app_h2_list), np.array(csn_app_h2_se_list)
        )
        wall_reg["flybys_used"] = csn_flyby_names
        wall_reg["velocities_kms"] = [round(v, 3) for v in csn_v_list]
        wall_reg["apparent_h2_h2o"] = [round(x, 6) for x in csn_app_h2_list]

    # Chemical disequilibrium calculation using wall-free E21_OSNB H2/H2O paired with
    # slow-CSN median CO2/H2O and CH4/H2O (since E21_OSNB scanned targeted m/z 2, 18, 28, 44 only)
    thermo_summary: Dict[str, Dict] = {}
    slow_csn_keys = [k for k, d in flyby_outputs.items() if d["source_mode"] == "CSN" and d["v_kms"] <= 8.5]
    if slow_csn_keys:
        h2_vals = [flyby_outputs[k]["SolverC_Physics"]["species"]["H2"]["mixing_ratio"] for k in slow_csn_keys]
        co2_vals = [flyby_outputs[k]["SolverC_Physics"]["species"]["CO2"]["mixing_ratio"] for k in slow_csn_keys]
        ch4_vals = [flyby_outputs[k]["SolverC_Physics"]["species"]["CH4"]["mixing_ratio"] for k in slow_csn_keys]
        f_h2_m = float(np.median(h2_vals))
        f_co2_m = float(np.median(co2_vals))
        f_ch4_m = float(np.median(ch4_vals))

        if "E21_OSNB" in flyby_outputs:
            e21 = flyby_outputs["E21_OSNB"]["SolverC_Physics"]["species"]
            f_h2_osnb = e21["H2"]["mixing_ratio"]
            se_h2_osnb = max(0.5 * (e21["H2"]["ci_high"] - e21["H2"]["ci_low"]) / 1.96, 0.1 * max(f_h2_osnb, 1e-4))
            se_co2_m = max(float(np.std(co2_vals)), 0.15 * max(f_co2_m, 1e-4))
            se_ch4_m = max(float(np.std(ch4_vals)), 0.15 * max(f_ch4_m, 1e-4))
            thermo_summary["E21_OSNB_WallFree_H2_DirectPlume"] = {
                "volatile_partition": 1.0,
                "inputs": {"H2_E21_OSNB": f_h2_osnb, "CO2_slow_CSN_median": f_co2_m, "CH4_slow_CSN_median": f_ch4_m},
                "grid": methanogenesis_mc_summary(
                    f_h2_osnb, se_h2_osnb, f_co2_m, se_co2_m, f_ch4_m, se_ch4_m, volatile_partition=1.0
                ),
            }
            thermo_summary["E21_OSNB_WallFree_H2_HenrysLaw_0p03"] = {
                "volatile_partition": 0.03,
                "ocean_m_h2_mmol_kg_approx": round(f_h2_osnb * 55.508 * 0.03 * 1000.0, 2),
                "inputs": {"H2_E21_OSNB": f_h2_osnb, "CO2_slow_CSN_median": f_co2_m, "CH4_slow_CSN_median": f_ch4_m},
                "grid": methanogenesis_mc_summary(
                    f_h2_osnb, se_h2_osnb, f_co2_m, se_co2_m, f_ch4_m, se_ch4_m, volatile_partition=0.03
                ),
            }

        thermo_summary["Slow_CSN_Median"] = {
            "flybys": slow_csn_keys,
            "inputs": {"H2": f_h2_m, "CO2": f_co2_m, "CH4": f_ch4_m},
            "grid": methanogenesis_mc_summary(
                f_h2_m, max(float(np.std(h2_vals)), 0.15 * max(f_h2_m, 1e-4)),
                f_co2_m, max(float(np.std(co2_vals)), 0.15 * max(f_co2_m, 1e-4)),
                f_ch4_m, max(float(np.std(ch4_vals)), 0.15 * max(f_ch4_m, 1e-4)),
            ),
        }

    out = {
        "elapsed_sec": round(time.time() - t0, 2),
        "flybys": flyby_outputs,
        "multi_flyby_h2_wall_regression": wall_reg,
        "thermodynamics_methanogenesis": thermo_summary,
    }

    res_dir = repo_root / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    (res_dir / "real_flybys_results.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


if __name__ == "__main__":
    res = run_unblind_real()
    print(f"Unblinded {len(res['flybys'])} flyby/mode spectra in {res['elapsed_sec']} s.")
    print("Multi-flyby H2 wall regression:", json.dumps(res["multi_flyby_h2_wall_regression"], indent=2))
