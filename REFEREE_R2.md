# REFEREE_R2.md — Independent CLEAN_ROOM R2 Verification Audit

**Target Repository:** `rpinho/enceladus-plume-inms-2026`
**Audit Date (UTC):** 2026-12-13
**Audited Commit:** `530c894`
**Bare Pytest Status:** `19/19 PASSED` in `0.97s` via `.venv/bin/pytest -v` (`pyproject.toml` active)

---

## VERDICT: ACCEPT

All **3 FATAL** and **3 MINOR** issues raised in `REFEREE_R1.md` have been cleanly resolved, locked into permanent pytest regression tests (`19/19` passing under bare `.venv/bin/pytest`), validated by a full 4,200-trial control swarm executed on HEAD (`ALL_GATES_PASSED = True`), and independently verified on all 9 real NASA PDS Cassini INMS Enceladus flyby/mode spectra.

---

## R1 Issue-by-Issue Verification Receipts

### FATAL-1: C1/C2 Gain Calibration & `m/z 18` (`H2O`) Distortion — **RESOLVED & VERIFIED**
- **Code Fix (`src/pds_io.py:97, 282–302`):** Replaced broken `2000 <= C1 <= 12000, C2 >= 5` filter and `1500.0` fallback with dead-time-corrected ratio-of-sums `sum(C1_dt) / sum(C2)` over `5,000 <= C1_ip <= 35,000, C2_ip >= 1.0` (`n >= 3, sum_c2 >= 5.0`) and nominal fallback `4500.0`, plus `TARGET` `ENCELADUS` filter.
- **Independent Verification:** Empirical gains (`E3: 4,028.0`, `E5: 4,336.0`, `E7: 4,288.5`, `E14: 5,420.4`, `E17: 5,420.1`, `E18: 4,503.9`, `E21: 4,558.5`) collapse `chi2_red` by `6×–10×` on `E7–E18` (`2.38, 2.96, 2.44, 2.26`), bring `CO2` (`0.44%–0.85%`, median `0.585%`) and `CH4` (`0.105%–0.190%`, median `0.121%`) into agreement with published Cassini INMS literature, eliminate the R1 fake `NH3` artifact (`0.00%–0.13%`, `Z <= 2.4`), and tighten 95% upper limits to `H2S < 5 ppm` and `PH3 < 6 ppm` (E18).
- **Regression Test:** `test_regression_c1_c2_gain_calibration_realistic_cassini_4500` (PASS).

### FATAL-2: Solver C `L-BFGS-B` Optimization Convergence & Monotonicity — **RESOLVED & VERIFIED**
- **Code Fix (`src/solvers.py:379–420`):** Implemented `solve_scaled` with characteristic variable scaling (`x_j / x_scales[j]`, `alpha / 0.01`), `maxiter=1000`, polish restart, and `opt_success` / `nll_full` reporting.
- **Independent Verification Across All 9/9 Real Spectra (`ALL_CHECKS_PASSED: True`):**
  - `opt_success == True` on 9/9 spectra for both `free_alpha` and `alpha_wall_fixed = 0.0`.
  - Strict monotonicity `nll(free_alpha) <= nll(alpha=0) + prior(0)` holds on 9/9 spectra (e.g., `E18_CSN: d_nll = +0.09 <= prior0 = 0.49`; `E5_CSN: d_nll = +0.62 <= prior0 = 2.65`).
  - Physical ordering `H2_free <= H2_nowall` holds on 9/9 spectra (`E18: 1.224% <= 1.580%`, `E21: 2.312% <= 2.897%`, `E5: 48.943% <= 51.250%`, `E21_OSNB: 0.315% == 0.315%`).
  - Exact match against saved `results/real_flybys_results.json` on all 9/9 spectra.
- **Regression Test:** `test_regression_solver_c_scaled_lbfgs_convergence_and_monotonicity` (PASS).

### FATAL-3: Stale 4,200-Trial Control Swarm — **RESOLVED & VERIFIED**
- **Verification:** File timestamps confirm `src/pds_io.py` (`10:45:50`) and `src/solvers.py` (`10:46:15`) were finalized prior to `results/controls_summary.json` (`10:50:13`, `elapsed_sec = 157.65 s`), which completed prior to `results/real_flybys_results.json` (`10:50:48`).
- **Control Gates on HEAD (`ALL_GATES_PASSED = True`):**
  - Gate 1 (2,000 injections): `10/10` unblended species passed (`97.9%–100.0%` recovery, `1.8%–6.8%` median relative error; `0.0%` `CO->N2` and `H2S->PH3` crosstalk).
  - Gate 2 (2,000 nulls): BG-only max FPR = `0.1%` (`<= 1.0%`); Scrambled-channel multi-fragment max FPR = `1.0%` (`<= 1.0%`), single-peak `HCN` = `3.0%` (`<= 3.0%`).
  - Gate 3 (200 Ti-wall `H2` ensembles): Solver C unbiased (`median native H2 = -0.002%`, `slope_z = 16.26`, `90.0%` `UL95 < 0.30%`), vs naive Solvers A (`+1.71%`) and B (`+1.63%`).

### MINOR-1, MINOR-2, MINOR-3 — **ALL RESOLVED & VERIFIED**
- **MINOR-1:** `src/thermodynamics.py:22` corrected to aqueous `ΔH°_r(298.15 K) = -230.2 kJ/mol`; Henry's-law `volatile_partition` parameter brackets direct plume (`vp = 1.0`: `-169.7` to `-126.1 kJ/mol`) and ocean-partitioned (`vp = 0.03`, `m_H2 ≈ 5.24 mmol/kg`: `-145.8` to `-93.5 kJ/mol`), with `P(ΔG_r < -20) = 0.9998` at `373 K, pH 11` accurately reported in `STATUS.md` and `GRIEF.md`. Locked in `test_regression_thermodynamics_aqueous_dh_and_henrys_law_partition` (PASS).
- **MINOR-2:** `E21_OSNB` `m/z 44` `bg_n_ip = 0` explicitly disclosed in `GRIEF.md` Grief 3.
- **MINOR-3:** `pyproject.toml` added (`19/19` bare `.venv/bin/pytest` PASS), dead `_poisson_nll_and_grad` stub removed from `src/solvers.py`, and `FREEZE.md:43` header fixed (`23 Species`).

---

## Final Assessment
The R2 revision is scientifically rigorous, transparent in `GRIEF.md` (including the honest downgrade of `NH3` to unconfirmed/tentative and disclosure of `HCN+C2H3+` blending, `CO/N2` degeneracy, and `E21_OSNB` ram-beaming/background caveats), quantitatively self-consistent, and reproducibly verified. **VERDICT: ACCEPT.**
