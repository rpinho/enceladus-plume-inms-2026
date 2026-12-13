"""Numerical proofs and concrete counterexamples for every assumption in ASSUMPTIONS.md."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from src.fragmentation import load_fragmentation_library
from src.pds_io import apply_dead_time_correction
from src.solvers import solve_bayesian_physics, solve_nnls
from src.thermodynamics import co2_fraction_of_dic, compute_methanogenesis_dg


def run_assumption_audits(repo_root: Path | None = None) -> dict:
    if repo_root is None:
        repo_root = Path(__file__).resolve().parent.parent
    lib = load_fragmentation_library(repo_root)
    sp = {s: i for i, s in enumerate(lib.species)}
    out = {}

    # 1. Mass-28 degeneracy: CO vs N2 vs C2H4
    m28_cols = lib.A_density[:, [sp["CO"], sp["N2"], sp["C2H4"]]]
    norms = np.linalg.norm(m28_cols, axis=0)
    cos_sim = (m28_cols.T @ m28_cols) / np.outer(norms, norms)
    svals = np.linalg.svd(m28_cols, compute_uv=False)
    out["A1_mass28_degeneracy"] = {
        "cosine_CO_N2": float(cos_sim[0, 1]),
        "cosine_CO_C2H4": float(cos_sim[0, 2]),
        "cosine_N2_C2H4": float(cos_sim[1, 2]),
        "singular_values": [float(s) for s in svals],
        "condition_number": float(svals[0] / max(svals[-1], 1e-12)),
    }

    # 2. Mass-34 degeneracy: H2S vs PH3, and concrete counterexample H2S + CH3OH mimicking PH3
    v_h2s = lib.A_density[:, sp["H2S"]]
    v_ph3 = lib.A_density[:, sp["PH3"]]
    v_meoh = lib.A_density[:, sp["CH3OH"]]
    cos_h2s_ph3 = float(np.dot(v_h2s, v_ph3) / (np.linalg.norm(v_h2s) * np.linalg.norm(v_ph3)))
    # Project PH3 onto span(H2S, CH3OH) in m/z 31..36
    M_sub = np.column_stack([v_h2s[30:36], v_meoh[30:36]])
    coef, _, _, _ = np.linalg.lstsq(M_sub, v_ph3[30:36], rcond=None)
    recon = M_sub @ np.maximum(coef, 0.0)
    cos_ph3_vs_mix = float(np.dot(v_ph3[30:36], recon) / (np.linalg.norm(v_ph3[30:36]) * np.linalg.norm(recon)))
    out["A2_mass34_degeneracy"] = {
        "cosine_H2S_PH3_full": cos_h2s_ph3,
        "cosine_PH3_vs_H2S_plus_CH3OH_mz31_36": cos_ph3_vs_mix,
        "mimic_coeffs_H2S_CH3OH": [float(c) for c in coef],
    }

    # 3. Single-flyby Ti-wall H2 collinearity proof
    v_h2 = lib.A_density[:, sp["H2"]]
    v_wall = np.zeros(99)
    v_wall[1] = 1.0  # pure m/z 2
    cos_h2_wall = float(np.dot(v_h2, v_wall) / (np.linalg.norm(v_h2) * np.linalg.norm(v_wall)))
    out["A3_ti_wall_h2_collinearity"] = {
        "cosine_H2_vs_pure_mz2_wall": cos_h2_wall,
        "h2_mz1_to_mz2_ratio": float(v_h2[0] / v_h2[1]),
        "h2o_mz1_to_mz18_ratio": float(lib.A_density[0, 0] / lib.A_density[17, 0]),
    }

    # 4. C1 dead-time / saturation bias counterexample
    # At true rate 40,000 counts/IP on m/z 18, raw C1 saturates/dead-time clips; without C2 crossover
    dt_losses = {}
    for c_ip in (1000.0, 10000.0, 20000.0, 40000.0):
        # Observed non-paralyzable C1 = c_true / (1 + c_true * tau / T_IP)
        c_obs = c_ip / (1.0 + c_ip * 60e-9 / 0.031)
        eff, used_c2, cens = apply_dead_time_correction(c_obs, c_ip / 1500.0, coadd=1.0, c1_c2_gain=1500.0)
        dt_losses[str(int(c_ip))] = {
            "raw_c1_obs": round(c_obs, 1),
            "fractional_loss_uncorrected": round(1.0 - c_obs / c_ip, 5),
            "corrected_eff": round(float(eff), 1) if eff is not None else None,
            "used_c2": used_c2,
        }
    out["A4_detector_deadtime_saturation"] = dt_losses

    # 5. Pure Poisson (eps_sys=0) vs Quasi-Poisson (eps_sys=0.03) false NH3 counterexample
    # Pure H2O spectrum with 2% calibration error on m/z 17 (0.2074 -> 0.2115), true NH3 = 0
    n_ip = np.full(99, 50.0)
    bg_n_ip = np.full(99, 150.0)
    mu_pure_h2o = 0.1 + 5000.0 * lib.A_density[:, 0].copy()
    mu_perturbed = mu_pure_h2o.copy()
    mu_perturbed[16] *= 1.02  # +2% calibration error on H2O m/z 17 fragment
    pc = np.round(mu_perturbed * n_ip)
    bc = np.round(0.1 * bg_n_ip)
    vm = np.ones(99, dtype=bool)
    res_no_sys = solve_bayesian_physics(pc, n_ip, bc, bg_n_ip, vm, lib, source_mode="OSNB", eps_sys=0.0, compute_profile_ul=False)
    res_with_sys = solve_bayesian_physics(pc, n_ip, bc, bg_n_ip, vm, lib, source_mode="OSNB", eps_sys=0.03, compute_profile_ul=False)
    j_nh3 = sp["NH3"]
    out["A5_pure_poisson_false_nh3_counterexample"] = {
        "true_NH3": 0.0,
        "h2o_mz17_cal_perturbation": "+2.0%",
        "pure_poisson_eps0_NH3_Z": round(float(res_no_sys.z_scores[j_nh3]), 2),
        "pure_poisson_eps0_NH3_ratio": round(float(res_no_sys.mixing_ratios[j_nh3]), 6),
        "quasi_poisson_eps0p03_NH3_Z": round(float(res_with_sys.z_scores[j_nh3]), 2),
        "quasi_poisson_eps0p03_NH3_ratio": round(float(res_with_sys.mixing_ratios[j_nh3]), 6),
    }

    # 6. NIST sensitivity scaling invariance of Z_j (numerical verification of mathematical proof)
    mu_h2s = 0.1 + 2000.0 * (lib.A_density[:, 0] + 0.002 * lib.A_density[:, sp["H2S"]])
    pc6 = np.round(mu_h2s * n_ip)
    res_orig = solve_bayesian_physics(pc6, n_ip, bc, bg_n_ip, vm, lib, source_mode="OSNB", compute_profile_ul=False)
    # Perturb H2S sensitivity by +30%
    from dataclasses import replace
    A_scaled = lib.A_density.copy()
    A_scaled[:, sp["H2S"]] *= 1.30
    lib_scaled = replace(lib, A_density=A_scaled)
    res_scaled = solve_bayesian_physics(pc6, n_ip, bc, bg_n_ip, vm, lib_scaled, source_mode="OSNB", compute_profile_ul=False)
    out["A6_sensitivity_scaling_invariance"] = {
        "Z_H2S_orig": round(float(res_orig.z_scores[sp["H2S"]]), 4),
        "Z_H2S_scaled_1p3x": round(float(res_scaled.z_scores[sp["H2S"]]), 4),
        "ratio_x_orig_over_x_scaled": round(
            float(res_orig.mixing_ratios[sp["H2S"]] / max(res_scaled.mixing_ratios[sp["H2S"]], 1e-12)), 4
        ),
    }

    # 7. Carbonate speciation sensitivity in methanogenesis Delta G_r
    out["A7_carbonate_speciation_sensitivity"] = {
        "alpha0_pH9_273K": float(co2_fraction_of_dic(9.0, 273.15)),
        "alpha0_pH11_273K": float(co2_fraction_of_dic(11.0, 273.15)),
        "dg_pH9_273K": round(compute_methanogenesis_dg(0.005, 0.005, 0.002, 273.15, 9.0), 2),
        "dg_pH11_273K": round(compute_methanogenesis_dg(0.005, 0.005, 0.002, 273.15, 11.0), 2),
        "dg_ignoring_speciation_273K": round(compute_methanogenesis_dg(0.005, 0.005, 0.002, 273.15, 3.0), 2),
    }

    res_dir = repo_root / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    (res_dir / "assumption_audits.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


if __name__ == "__main__":
    print(json.dumps(run_assumption_audits(), indent=2))
