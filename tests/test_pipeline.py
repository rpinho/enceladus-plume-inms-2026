"""Permanent pytest unit and regression tests for the Enceladus INMS pipeline."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from src.fragmentation import SPECIES_BASIS, build_velocity_adjusted_matrix, load_fragmentation_library
from src.pds_io import apply_dead_time_correction
from src.solvers import (
    fit_multi_flyby_h2_wall,
    solve_bayesian_physics,
    solve_lasso_bootstrap,
    solve_nnls,
)
from src.thermodynamics import co2_fraction_of_dic, compute_methanogenesis_dg
from src.unblind_real import run_unblind_real


def test_fragmentation_library_loads_all_23_species():
    lib = load_fragmentation_library()
    assert lib.species == SPECIES_BASIS
    assert len(lib.species) == 23
    assert lib.A_density.shape == (99, 23)
    assert np.all(lib.sensitivities > 0)
    # H2O major peak is m/z 18 (index 17) with A_density == 1.0
    assert np.isclose(lib.A_density[17, 0], 1.0, atol=1e-6)
    # Check NIST species loaded cleanly
    for sp in ("H2S", "PH3", "CH3OH", "CH2O", "C3H6", "C4H10", "O2"):
        assert lib.sources[sp] == "NIST_JDX"
        j = lib.species.index(sp)
        assert np.max(lib.A_cracking[:, j]) == pytest.approx(1.0, abs=1e-6)


def test_velocity_adjusted_matrix_osnb_vs_csn():
    lib = load_fragmentation_library()
    A_slow = build_velocity_adjusted_matrix(lib, v_kms=7.5, source_mode="CSN")
    A_osnb = build_velocity_adjusted_matrix(lib, v_kms=17.7, source_mode="OSNB")
    A_fast = build_velocity_adjusted_matrix(lib, v_kms=17.7, source_mode="CSN")

    assert np.allclose(A_slow, lib.A_density)
    assert np.allclose(A_osnb, lib.A_density)
    # Fast CSN shifts heavy organic C3H8 intensity from m/z >= 29 to lighter fragments
    j_c3h8 = lib.species.index("C3H8")
    assert A_fast[43, j_c3h8] < lib.A_density[43, j_c3h8]
    assert A_fast[27, j_c3h8] > lib.A_density[27, j_c3h8]


def test_dead_time_and_c2_crossover():
    # Low counts: tiny dead-time correction
    eff, used_c2, cens = apply_dead_time_correction(1000.0, 0.0, coadd=1.0)
    assert not used_c2 and not cens and eff is not None
    assert eff > 1000.0 and eff < 1005.0

    # High C1 with valid C2 -> crossover to C2 * gain
    eff2, used_c2_2, cens2 = apply_dead_time_correction(25000.0, 20.0, coadd=1.0, c1_c2_gain=1400.0)
    assert used_c2_2 and not cens2
    assert eff2 == pytest.approx(28000.0)

    # Saturated C1 without C2 -> censored
    eff3, used_c2_3, cens3 = apply_dead_time_correction(60000.0, 0.0, coadd=1.0)
    assert eff3 is None and not used_c2_3 and cens3


def test_blinding_guard_blocks_without_passed_controls(tmp_path: Path):
    with pytest.raises(RuntimeError, match="BLINDING GUARD"):
        run_unblind_real(repo_root=tmp_path)

    (tmp_path / "results").mkdir()
    (tmp_path / "results" / "controls_summary.json").write_text(
        json.dumps({"gates": {"ALL_GATES_PASSED": False}}), encoding="utf-8"
    )
    with pytest.raises(RuntimeError, match="BLINDING GUARD"):
        run_unblind_real(repo_root=tmp_path)


def test_all_three_solvers_recover_planted_spectrum():
    lib = load_fragmentation_library()
    rng = np.random.default_rng(7)
    sp_idx = {s: i for i, s in enumerate(lib.species)}

    x_true = np.zeros(len(lib.species))
    x_true[sp_idx["H2O"]] = 2500.0
    x_true[sp_idx["CO2"]] = 2500.0 * 0.006
    x_true[sp_idx["CH4"]] = 2500.0 * 0.003
    x_true[sp_idx["HCN"]] = 2500.0 * 0.0025
    x_true[sp_idx["H2S"]] = 2500.0 * 0.0020

    n_ip = np.full(99, 50.0)
    bg_n_ip = np.full(99, 150.0)
    bg_rate = np.full(99, 0.1)
    mu = bg_rate + lib.A_density @ x_true
    pc = rng.poisson(mu * n_ip).astype(float)
    bc = rng.poisson(bg_rate * bg_n_ip).astype(float)
    vm = np.ones(99, dtype=bool)

    res_a = solve_nnls(pc, n_ip, bc, bg_n_ip, vm, lib)
    res_b = solve_lasso_bootstrap(pc, n_ip, bc, bg_n_ip, vm, lib, n_boot=30, rng=rng)
    res_c = solve_bayesian_physics(
        pc, n_ip, bc, bg_n_ip, vm, lib, v_kms=8.0, source_mode="OSNB", compute_profile_ul=True
    )

    for res in (res_a, res_b, res_c):
        assert np.all(res.x_hat >= 0.0)
        for sp, true_f in (("CO2", 0.006), ("CH4", 0.003), ("HCN", 0.0025), ("H2S", 0.0020)):
            j = sp_idx[sp]
            assert res.z_scores[j] >= 4.0, f"{res.solver_name} missed {sp}: Z={res.z_scores[j]}"
            assert abs(res.mixing_ratios[j] - true_f) / true_f < 0.30
    # Profile UL ordering check for Solver C
    assert np.all(res_c.ci_low <= res_c.mixing_ratios + 1e-9)
    assert np.all(res_c.ci_high >= res_c.mixing_ratios - 1e-9)


def test_multi_flyby_h2_wall_regression():
    v = np.array([7.4, 7.5, 7.7, 8.2, 14.4, 17.7])
    # Pure wall artifact: 0 native H2 + 0.0015 * v
    y = 0.0 + 0.0015 * v
    s = np.full_like(v, 0.0005)
    reg = fit_multi_flyby_h2_wall(v, y, s)
    assert abs(reg["native_h2_v0"]) < 1e-6
    assert reg["slope_per_kms"] == pytest.approx(0.0015, abs=1e-6)
    assert reg["slope_z"] > 10.0


def test_thermodynamics_methanogenesis_exergonic():
    # At Enceladus-like H2=0.5%, CO2=0.5%, CH4=0.2%, T=273 K, pH=9.5 -> strongly exergonic
    dg = compute_methanogenesis_dg(0.005, 0.005, 0.002, T_K=273.15, pH=9.5)
    assert dg < -50.0
    # Higher pH reduces neutral CO2(aq) fraction alpha_0
    assert co2_fraction_of_dic(11.0, 298.15) < co2_fraction_of_dic(9.0, 298.15)


def test_regression_single_channel_spike_rejected_by_secondary_fragment_check():
    """
    Regression test for bug caught in Swarm-the-Nulls scrambled-channel control:
    A single-channel 150-count unmodeled spike on m/z 78 (with zero counts at
    C6H6 secondary fragments m/z 77, 52, 51, 50) must NOT falsely trigger C6H6
    in Solver C, while a genuine C6H6 spectrum with secondary fragments MUST be recovered.
    """
    lib = load_fragmentation_library()
    j_c6h6 = lib.species.index("C6H6")
    n_ip = np.full(99, 40.0)
    bg_n_ip = np.full(99, 120.0)
    bg_rate = np.full(99, 0.15)
    vm = np.ones(99, dtype=bool)

    # Case 1: Fake single-channel spike at m/z 78 only (150 excess counts)
    mu_fake = bg_rate + 1800.0 * lib.A_density[:, 0]
    pc_fake = np.round(mu_fake * n_ip)
    pc_fake[77] += 150.0  # m/z 78 spike ONLY
    bc = np.round(bg_rate * bg_n_ip)

    res_fake = solve_bayesian_physics(
        pc_fake, n_ip, bc, bg_n_ip, vm, lib, v_kms=8.0, source_mode="CSN", compute_profile_ul=False
    )
    assert res_fake.z_scores[j_c6h6] < 3.0, f"Single-channel spike falsely triggered C6H6: Z={res_fake.z_scores[j_c6h6]}"

    # Case 2: Genuine C6H6 with full 70 eV cracking pattern (same ~150 counts at m/z 78)
    x_c6h6 = 150.0 / (40.0 * lib.A_density[77, j_c6h6])
    mu_real = bg_rate + 1800.0 * lib.A_density[:, 0] + x_c6h6 * lib.A_density[:, j_c6h6]
    pc_real = np.round(mu_real * n_ip)

    res_real = solve_bayesian_physics(
        pc_real, n_ip, bc, bg_n_ip, vm, lib, v_kms=8.0, source_mode="CSN", compute_profile_ul=False
    )
    assert res_real.z_scores[j_c6h6] >= 8.0, f"Genuine C6H6 missed: Z={res_real.z_scores[j_c6h6]}"


def test_regression_no_rectification_bias_in_secondary_fragment_sum():
    """
    Regression test for half-normal rectification-bias bug:
    Summing max(0, resid) across 5 noisy secondary channels of C6H6 created +5 counts
    of fake secondary excess, allowing a 35-count single-channel spike at m/z 78 to
    bypass the secondary-fragment consistency check. Summing signed residuals first
    must reject the 35-count spike cleanly.
    """
    lib = load_fragmentation_library()
    j_c6h6 = lib.species.index("C6H6")
    n_ip = np.full(99, 40.0)
    bg_n_ip = np.full(99, 120.0)
    bg_rate = np.full(99, 0.15)
    vm = np.ones(99, dtype=bool)

    mu = bg_rate + 1800.0 * lib.A_density[:, 0]
    pc = np.round(mu * n_ip)
    bc = np.round(bg_rate * bg_n_ip)
    # Plant 35-count spike at m/z 78, and zero-mean +/-2 noise across secondary channels (m/z 77, 52, 51, 50, 39)
    pc[77] += 35.0
    pc[76] += 2.0
    pc[51] -= 2.0
    pc[50] += 2.0
    pc[49] -= 2.0

    res = solve_bayesian_physics(
        pc, n_ip, bc, bg_n_ip, vm, lib, v_kms=8.0, source_mode="CSN", compute_profile_ul=False
    )
    assert res.z_scores[j_c6h6] < 3.0, f"Rectification bias let 35-count spike pass: Z={res.z_scores[j_c6h6]}"


def test_regression_secondary_peak_spike_with_empty_base_peak_rejected():
    """
    Regression test for Trial-7 scrambled-null bug:
    A 160-count spike on C6H6 secondary peak m/z 77 while the 100% base peak m/z 78
    is empty (at background) previously produced Z_C6H6 = 16.93 because only secondary
    channels were checked. Base-peak consistency must reject this with Z_C6H6 == 0.0.
    """
    lib = load_fragmentation_library()
    j_c6h6 = lib.species.index("C6H6")
    n_ip = np.full(99, 40.0)
    bg_n_ip = np.full(99, 120.0)
    bg_rate = np.full(99, 0.15)
    vm = np.ones(99, dtype=bool)

    mu = bg_rate + 1800.0 * lib.A_density[:, 0]
    pc = np.round(mu * n_ip)
    bc = np.round(bg_rate * bg_n_ip)
    pc[76] += 160.0  # spike on m/z 77 (secondary peak), while m/z 78 (base peak) stays at background!

    res = solve_bayesian_physics(
        pc, n_ip, bc, bg_n_ip, vm, lib, v_kms=8.0, source_mode="CSN", compute_profile_ul=False
    )
    assert res.z_scores[j_c6h6] == 0.0, f"Secondary-peak spike with empty base peak gave Z={res.z_scores[j_c6h6]}"


def test_regression_l1a_05_lowercase_headers_and_ms_time_ca(tmp_path: Path):
    """
    Regression test for PDS3 L1A_05 schema: lowercase headers, `mass_per_charge`
    instead of `MASS`, and `time_ca` in milliseconds (`ms` on line 2).
    """
    from src.pds_io import extract_flyby_spectra

    csv_file = tmp_path / "mock_L1A_05.CSV"
    lines = [
        "time_ca,source,data_reliability,coadd_cnt,mass_per_charge,alt_t,sc_vel_t_x,sc_vel_t_y,sc_vel_t_z,c1counts,c2counts",
        "ms,,,,Da/z,km,km/s,km/s,km/s,,",
        "time_ca (ms),source,data_reliability,coadd_cnt,mass_per_charge (Da/z),alt_t (km),vx,vy,vz,c1counts,c2counts",
    ]
    # Plume rows at -10000 ms (-10 s) across 6 masses
    for mz, cnt in ((2, 50), (16, 20), (17, 200), (18, 1000), (28, 30), (44, 40)):
        lines.append(f"-10000,\"csn\",0,1,{mz}.0,75.0,6.0,4.0,2.0,{cnt},0")
    # Background rows at -500000 ms (-500 s)
    for mz in (2, 16, 17, 18, 28, 44):
        lines.append(f"-500000,\"csn\",0,1,{mz}.0,3000.0,6.0,4.0,2.0,1,0")
    csv_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    specs = extract_flyby_spectra("MOCK", [csv_file])
    assert "CSN" in specs
    sp = specs["CSN"]
    assert sp.plume_counts[17] > 999.0  # m/z 18 captured at -10 s
    assert sp.bg_counts[17] >= 1.0      # m/z 18 bg captured at -500 s
    assert sp.v_kms == pytest.approx(np.sqrt(6.0**2 + 4.0**2 + 2.0**2), abs=1e-4)


def test_regression_e21_osnb_4_channel_scan_retained(tmp_path: Path):
    """
    Regression test for E21 OSNB bug: Cassini E21 OSNB scanned only 4 targeted
    mass channels (m/z 2, 18, 28, 44). Previously `valid_mask.sum() < 5` dropped
    E21_OSNB completely. It must be retained when >= 2 valid channels exist.
    """
    from src.pds_io import extract_flyby_spectra

    csv_file = tmp_path / "mock_E21_OSNB.CSV"
    lines = [
        "TIME_CA,SOURCE,DATA_RELIABILITY,COADD_CNT,MASS,ALT_T,SC_VEL_T_X,SC_VEL_T_Y,SC_VEL_T_Z,C1COUNTS,C2COUNTS",
        "s,,,,Da,km,km/s,km/s,km/s,,",
        "TIME_CA,SOURCE,DATA_RELIABILITY,COADD_CNT,MASS,ALT_T,vx,vy,vz,C1COUNTS,C2COUNTS",
    ]
    for mz, cnt in ((2, 1100), (18, 35000), (28, 15), (44, 60)):
        lines.append(f"5.0,\"OSNB\",0,1,{mz}.0,49.0,6.0,6.0,0.0,{cnt},0")
    csv_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    specs = extract_flyby_spectra("E21_MOCK", [csv_file])
    assert "OSNB" in specs
    assert int(specs["OSNB"].valid_mask.sum()) == 4


def test_regression_co2_not_zeroed_by_overlapping_co_at_mz28():
    """
    Regression test for E18/E21 CO2 secondary-fragment bug:
    When CO2 (1.1%, 95,000 counts at m/z 44) coexists with strong CO (2-4% at m/z 28),
    a slight over-prediction of CO at m/z 28 previously caused mu_other-subtracted
    s_obs to drop to 0 and falsely zeroed Z_CO2 to 0.0. Total-count Poisson deviance
    must preserve CO2 at Z > 30.
    """
    lib = load_fragmentation_library()
    sp = {s: i for i, s in enumerate(lib.species)}
    n_ip = np.full(99, 100.0)
    bg_n_ip = np.full(99, 300.0)
    bg_rate = np.full(99, 0.2)
    vm = np.ones(99, dtype=bool)

    x_true = np.zeros(len(lib.species))
    x_true[sp["H2O"]] = 8000.0
    x_true[sp["CO2"]] = 8000.0 * 0.011
    x_true[sp["CO"]] = 8000.0 * 0.035
    x_true[sp["NH3"]] = 8000.0 * 0.015
    x_true[sp["CH4"]] = 8000.0 * 0.0025

    mu = bg_rate + lib.A_density @ x_true
    pc = np.round(mu * n_ip)
    # Perturb m/z 28 down by 2% (within 3% calibration floor) to trigger the old bug
    pc[27] = np.round(pc[27] * 0.98)
    bc = np.round(bg_rate * bg_n_ip)

    res = solve_bayesian_physics(pc, n_ip, bc, bg_n_ip, vm, lib, v_kms=7.5, source_mode="CSN", compute_profile_ul=False)
    assert res.z_scores[sp["CO2"]] > 30.0, f"CO2 falsely zeroed: Z={res.z_scores[sp['CO2']]}"


def test_regression_partial_scan_osnb_masks_unobserved_species():
    """
    Regression test for E21_OSNB 4-channel scan (m/z 2, 18, 28, 44):
    Previously, unobserved species (e.g. C4H6 with base peak m/z 54) floated to
    huge values to absorb m/z 2 when x_H2=0, falsely giving Z_H2=0.0 despite
    a clear wall-free H2 excess. Masking species whose base peak is unobserved
    must recover Z_H2 >= 3.0 on the E21_OSNB counts.
    """
    lib = load_fragmentation_library()
    sp = {s: i for i, s in enumerate(lib.species)}
    vm = np.zeros(99, dtype=bool)
    pc = np.zeros(99, dtype=float)
    pn = np.zeros(99, dtype=float)
    bc = np.zeros(99, dtype=float)
    bn = np.zeros(99, dtype=float)

    # Exact E21_OSNB targeted 4-channel counts
    for mz, n_ip_v, cnt_v in ((2, 1129, 1121), (18, 465, 35035), (28, 233, 15), (44, 431, 61)):
        vm[mz - 1] = True
        pn[mz - 1] = float(n_ip_v)
        pc[mz - 1] = float(cnt_v)
        bn[mz - 1] = 1000.0
        bc[mz - 1] = 10.0

    res = solve_bayesian_physics(pc, pn, bc, bn, vm, lib, v_kms=8.5, source_mode="OSNB", compute_profile_ul=False)
    assert res.z_scores[sp["H2"]] >= 3.0, f"E21_OSNB H2 significance collapsed: Z={res.z_scores[sp['H2']]}"
    assert res.x_hat[sp["C4H6"]] == 0.0


def test_regression_co2_7pct_mz28_residual_not_rejected():
    """
    Regression test for E18/E21 CO2 secondary-fragment threshold:
    When total m/z 28 counts are ~1072 vs predicted ~1157 (7.4% residual, 92.6% present),
    CO2 must NOT be rejected by the missing-secondary-fragment gate.
    """
    lib = load_fragmentation_library()
    sp = {s: i for i, s in enumerate(lib.species)}
    n_ip = np.full(99, 100.0)
    bg_n_ip = np.full(99, 300.0)
    bg_rate = np.full(99, 0.2)
    vm = np.ones(99, dtype=bool)

    x_true = np.zeros(len(lib.species))
    x_true[sp["H2O"]] = 8000.0
    x_true[sp["CO2"]] = 8000.0 * 0.011
    x_true[sp["CO"]] = 8000.0 * 0.035
    mu = bg_rate + lib.A_density @ x_true
    pc = np.round(mu * n_ip)
    pc[27] = np.round(pc[27] * 0.92)  # 8% dip on m/z 28 (92% still present!)
    bc = np.round(bg_rate * bg_n_ip)

    res = solve_bayesian_physics(pc, n_ip, bc, bg_n_ip, vm, lib, v_kms=7.5, source_mode="CSN", compute_profile_ul=False)
    assert res.z_scores[sp["CO2"]] > 30.0, f"CO2 falsely zeroed on 8% m/z 28 dip: Z={res.z_scores[sp['CO2']]}"


def test_regression_no_nondeterministic_builtin_hash_in_unblind_real():
    """
    Regression test for fresh-clone reproducibility bug:
    Python's built-in `hash(str)` is salted per process (`PYTHONHASHSEED`), causing
    SolverB bootstrap Z-scores to drift across runs. `unblind_real.py` must use
    deterministic `hashlib.sha256` instead of `hash(`.
    """
    src_text = (Path(__file__).resolve().parent.parent / "src" / "unblind_real.py").read_text(encoding="utf-8")
    assert "hash(" not in src_text, "Non-deterministic built-in hash() found in src/unblind_real.py"
    assert "hashlib.sha256" in src_text


def test_regression_c1_c2_gain_calibration_realistic_cassini_4500(tmp_path: Path):
    """
    Regression test for FATAL-1:
    At true Cassini INMS C1/C2 gain ~4,600, C1 <= 12,000 yields C2 <= 2.6 < 5.0,
    so the old overlap window (2000<=C1<=12000, C2>=5) failed and fell back to 1,500,
    corrupting m/z 18 H2O by 2.2x-2.9x. The fixed overlap window (5000<=C1<=35000, C2>=1)
    with dead-time-corrected ratio-of-sums must recover ~4,600 cleanly and filter TARGET.
    """
    from src.pds_io import DEAD_TIME_SEC, T_IP_SEC, extract_flyby_spectra

    true_gain = 4600.0
    csv_file = tmp_path / "mock_gain_4600.CSV"
    lines = [
        "time_ca,target,source,data_reliability,coadd_cnt,mass_per_charge,alt_t,sc_vel_t_x,sc_vel_t_y,sc_vel_t_z,c1counts,c2counts",
        "ms,,,,,Da/z,km,km/s,km/s,km/s,,",
        "time_ca (ms),target,source,data_reliability,coadd_cnt,mass_per_charge,alt_t,vx,vy,vz,c1counts,c2counts",
    ]
    # Add 10 overlap rows on m/z 18 at true rates 10,000..32,000 cnt/IP
    for k, c_true in enumerate(np.linspace(10000.0, 32000.0, 10)):
        c1_obs = c_true / (1.0 + c_true * DEAD_TIME_SEC / T_IP_SEC)
        c2_obs = c_true / true_gain
        lines.append(f"{k*1000},\"ENCELADUS\",\"csn\",0,1,18.0,74.0,7.5,0.0,0.0,{c1_obs:.2f},{c2_obs:.4f}")
    # Add a secondary mass channel and a stray non-Enceladus row that must be ignored
    lines.append("1000,\"ENCELADUS\",\"csn\",0,1,17.0,74.0,7.5,0.0,0.0,4200.0,0.0")
    lines.append("1000,\"EPIMETHEUS\",\"csn\",0,1,18.0,74.0,7.5,0.0,0.0,999999.0,999.0")
    csv_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    specs = extract_flyby_spectra("MOCK_4600", [csv_file])
    assert "CSN" in specs
    sp = specs["CSN"]
    assert sp.c1_c2_gain == pytest.approx(true_gain, rel=0.01)
    assert sp.plume_rate[17] == pytest.approx(21000.0, rel=0.02)


def test_regression_solver_c_scaled_lbfgs_convergence_and_monotonicity():
    """
    Regression test for FATAL-2:
    Unscaled L-BFGS-B failed to converge (maxiter=400, success=False) on high-count
    CSN spectra (x_H2O ~ 25,000, alpha ~ 1e-3), causing nll(free_alpha) > nll(alpha=0)
    by +80 to +140 units. Variable scaling must achieve opt_success=True and strict
    monotonicity nll_free <= nll_fix0 + prior(alpha=0) + 1e-3.
    """
    lib = load_fragmentation_library()
    sp = {s: i for i, s in enumerate(lib.species)}
    rng = np.random.default_rng(2026)

    for v_kms in (7.5, 17.7):
        x_true = np.zeros(len(lib.species))
        x_true[sp["H2O"]] = 25000.0
        x_true[sp["H2"]] = 25000.0 * 0.015
        x_true[sp["CO2"]] = 25000.0 * 0.006
        x_true[sp["CH4"]] = 25000.0 * 0.002
        x_true[sp["NH3"]] = 25000.0 * 0.004

        n_ip = np.full(99, 60.0)
        bg_n_ip = np.full(99, 200.0)
        bg_rate = np.full(99, 0.2)
        mu = bg_rate + lib.A_density @ x_true
        pc = rng.poisson(mu * n_ip).astype(float)
        bc = rng.poisson(bg_rate * bg_n_ip).astype(float)
        vm = np.ones(99, dtype=bool)

        res_free = solve_bayesian_physics(
            pc, n_ip, bc, bg_n_ip, vm, lib, v_kms=v_kms, source_mode="CSN", compute_profile_ul=False
        )
        res_fix0 = solve_bayesian_physics(
            pc, n_ip, bc, bg_n_ip, vm, lib, v_kms=v_kms, source_mode="CSN",
            compute_profile_ul=False, alpha_wall_fixed=0.0,
        )
        assert res_free.extra["opt_success"] is True, f"free_alpha failed to converge at v={v_kms}"
        assert res_fix0.extra["opt_success"] is True, f"alpha=0 failed to converge at v={v_kms}"

        alpha_mean = 0.002 + 0.0015 * max(0.0, v_kms - 7.0)
        alpha_std = 0.0025 + 0.0005 * max(0.0, v_kms - 7.0)
        prior_at_0 = 0.5 * (alpha_mean / alpha_std) ** 2
        assert res_free.extra["nll_full"] <= res_fix0.extra["nll_full"] + prior_at_0 + 1e-3
        assert res_free.mixing_ratios[sp["H2"]] <= res_fix0.mixing_ratios[sp["H2"]] + 1e-3


def test_regression_thermodynamics_aqueous_dh_and_henrys_law_partition():
    """
    Regression test for MINOR-1:
    Verify aqueous Delta H^0_r(298.15 K) = -230.2 kJ/mol (not gas-phase -253.0)
    and Henry's-law volatile partitioning shifts Delta G_r less negative while remaining exergonic.
    """
    from src.thermodynamics import standard_dg0_methanogenesis_aq

    # At 373.15 K: -230.2 + (373.15/298.15)*(-193.2 - (-230.2)) = -183.89 kJ/mol
    dg0_373 = standard_dg0_methanogenesis_aq(373.15)
    assert dg0_373 == pytest.approx(-183.89, abs=0.1)

    dg_direct = compute_methanogenesis_dg(0.00315, 0.005, 0.0012, T_K=273.15, pH=9.5, volatile_partition=1.0)
    dg_henry = compute_methanogenesis_dg(0.00315, 0.005, 0.0012, T_K=273.15, pH=9.5, volatile_partition=0.03)
    assert dg_henry > dg_direct + 20.0  # Henry's-law partitioning reduces exergonicity by ~24-35 kJ/mol
    assert dg_henry < -80.0             # Still strongly exergonic for methanogenesis








