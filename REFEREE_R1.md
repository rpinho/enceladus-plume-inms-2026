# REFEREE_R1.md — Independent CLEAN_ROOM Audit

**Target Repository:** `rpinho/enceladus-plume-inms-2026`
**Audit Date (UTC):** 2026-12-13
**Audited Commit:** `99ca5e3`
**Pytest Status:** `16/16 PASSED` via `.venv/bin/python -m pytest -v` (fails with `ModuleNotFoundError: No module named 'src'` under bare `.venv/bin/pytest`).

---

## VERDICT: REVISE

Despite strong pre-registration discipline, clean modularity, and an honest `GRIEF.md`, the unblinded CSN results contain **three FATAL defects** that quantitatively invalidate the headline CSN mixing ratios, `NH3` detections, Ti-wall `H2` slope (`45.9σ`), CSN upper limits (`H2S < 11 ppm`, `PH3 < 15 ppm`), and the `CO2`/`CH4` inputs to `ΔG_r`. Conversely, the wall-free `E21_OSNB` native `H2/H2O = 0.315%` (`Z = 3.48`) measurement is unaffected by the C1/C2 bug and independently verified by hand.

---

## FATAL Issues (Must Fix, Re-Run 4,200-Trial Controls, and Re-Unblind)

### FATAL-1: Broken C1/C2 Gain Calibration Corrupted `m/z 18` (`H2O`) by `2.2×–2.9×` Across All Deep CSN Flybys
- **Location:** `src/pds_io.py:97`, `src/pds_io.py:282`, `src/pds_io.py:288`, `src/pds_io.py:141–145`.
- **Root Cause:**
  1. `NOMINAL_C1_C2_GAIN = 1500.0` (`src/pds_io.py:97`) is ~3× lower than the actual Cassini INMS C1/C2 gain ratio in the NASA PDS L1A data (`3,864–5,494` empirically across `5,000 <= C1 <= 30,000, C2 > 0`).
  2. `src/pds_io.py:282` requires `2000.0 <= c1_ip <= 12000.0 and c2_ip >= 5.0` to empirically calibrate `c1_c2_gain`. At a true gain of `~4,500`, `c1_ip = 12,000` produces only `c2_ip ≈ 2.7 < 5.0`. Thus, the overlap filter collected `< 3` samples on `E5, E7, E14, E17, E21` (falling back to `1500.0`) and only downward-biased noise rows on `E18` (`c1_c2_gain = 1251.4`).
  3. Whenever `c1_per_ip >= 15000` (`11–59` plume rows per deep CSN flyby, overwhelmingly on `m/z 18` `H2O`), `apply_dead_time_correction` discarded `C1` and substituted `C2 * 1500` (or `C2 * 1251.4`), slashing `m/z 18` counts by **2.18× to 2.91×** while leaving `m/z 17, 16, 1, 2, 28, 44` on `C1`:

| Flyby | Empirical `sum(C1)/sum(C2)` `[5k–30k]` | Pipeline `c1_c2_gain` | Raw `mz18_rate` (cnt/IP) | Pipeline `mz18_rate` (cnt/IP) | Distortion | Raw `mz17/mz18` | Pipeline `mz17/mz18` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `E5_CSN` | `4,187.3` (n=43) | `1,500.0` | `10,512.2` | `4,048.3` | **2.60× low** | `0.226` | `0.595` |
| `E7_CSN` | `3,955.9` (n=20) | `1,500.0` | `14,260.7` | `6,217.9` | **2.29× low** | `0.226` | `0.526` |
| `E14_CSN` | `5,298.0` (n=72) | `1,500.0` | `21,070.0` | `8,282.4` | **2.54× low** | `0.240` | `0.374` |
| `E17_CSN` | `5,493.7` (n=80) | `1,500.0` | `19,516.5` | `7,783.7` | **2.51× low** | `0.238` | `0.371` |
| `E18_CSN` | `4,614.4` (n=69) | `1,251.4` | `24,549.9` | `8,444.9` | **2.91× low** | `0.247` | `0.370` |
| `E21_CSN` | `4,284.1` (n=14) | `1,500.0` | `19,314.3` | `8,843.0` | **2.18× low** | `0.247` | `0.259` |

- **Direct Verification on `E18_CSN` (Replacing `1251.4` with Empirical `4614.4`):**
  - `chi2_red` (Solver C) collapses **10×** from `21.73` to `2.14` (and Solver A from `15.14` to `2.86`), refuting `GRIEF.md` Grief 4's attribution of `chi2_red = 14–30` to ice-grain impacts.
  - `H2O` rate increases **2.33×** (`11,600.1 -> 27,044.7 counts/IP`).
  - `NH3/H2O` collapses **16.8×** from `1.767%` to `0.105%` — proving that the claimed `1.14%–1.81%` (`Z = 12.5–20.1`) `NH3` detections in `E7–E21` were predominantly a fake `m/z 17` excess induced by slashing `m/z 18`.
  - `CO2/H2O` drops `2.4×` (`1.091% -> 0.459%`), `CH4/H2O` drops `2.0×` (`0.222% -> 0.110%`), `H2/H2O` drops `3.5×` (`5.520% -> 1.592%`).
  - All CSN mixing ratios, upper limits (`H2S < 11 ppm`, `PH3 < 15 ppm` from `E18_CSN`), the Ti-wall `45.9σ` / `67×` climb, and the `CO2`/`CH4` inputs to `ΔG_r` must be recomputed after fixing C1/C2 calibration (e.g., calibrating `sum(C1_deadtime_corr) / sum(C2)` over `5,000 <= C1_ip <= 35,000` and `C2_ip >= 1` with dead-time correction applied to `C1` before ratioing, and updating the fallback nominal gain to `~4,500`).
- **Unaffected Result:** `E21_OSNB` has `n_c2_crossover_rows = 0` (`mz18_rate = 75.48 counts/IP`), so `E21_OSNB` `H2/H2O = 0.3147%` (`Z = 3.48`) is verified clean.

### FATAL-2: Solver C `L-BFGS-B` Optimization Failure & Premature Stopping on Real CSN Flybys
- **Location:** `src/solvers.py:406–424`.
- **Root Cause:** Passing `x_H2O ~ 1e4` and `alpha_wall ~ 1e-3` unscaled into `L-BFGS-B` creates ~`10^14` Hessian ill-conditioning. `res_full.success` is never checked.
- **Exact Receipts on Real PDS Flybys:**
  - `free_alpha=True` hits `maxiter=400` (`success=False`) on `E17_CSN`, `E18_CSN`, `E21_CSN`, `E3_CSN`.
  - `alpha_wall_fixed=0.0` hits `maxiter=400` (`success=False`) on `E7_CSN`, `E14_CSN`, `E17_CSN`, `E18_CSN`, `E21_CSN`, `E5_CSN`.
  - Worse, `nll_full` for the **larger** `free_alpha >= 0` model is **56 to 140 log-likelihood units WORSE** than its own strict subset `alpha_wall_fixed = 0.0`:
    - `E7_CSN`: `nll_free = -60,599.38` vs `nll_fix0 = -60,679.86` (`+80.5` worse)
    - `E14_CSN`: `nll_free = -69,648.79` vs `nll_fix0 = -69,750.04` (`+101.2` worse)
    - `E18_CSN`: `nll_free = -74,025.51` vs `nll_fix0 = -74,164.49` (`+139.0` worse)
    - `E5_CSN`: `nll_free = -114,174.56` vs `nll_fix0 = -114,276.31` (`+101.8` worse)
  - This directly caused the unphysical contradiction in `results/real_flybys_report.md` where Solver C with `alpha_wall > 0` reports **higher** native `H2/H2O` (`E18: 5.467%`, `E21: 6.871%`, `E5: 77.949%`) than `apparent_h2_h2o_nowall` (`3.832%`, `5.831%`, `69.601%`).
- **Required Fix:** Scale optimization variables by characteristic magnitudes (e.g., `x_j / scale_j`, `alpha / 0.01`), increase `maxiter` / verify `res_full.success`, and add a permanent pytest regression test asserting `nll(free_alpha) <= nll(alpha=0) + 0.5*(alpha_prior_mean/alpha_prior_std)**2 + 1e-3`.

### FATAL-3: Post-Unblinding Modification of Solver C Without Re-Running the 4,200-Trial Controls
- **Location:** `git diff 42baa9f..HEAD -- src/solvers.py` (`src/solvers.py:51–55`, `474–508`) vs `results/controls_summary.json` (timestamp `Dec 13 09:35`, commit `42baa9f`).
- **Root Cause:** After unblinding real flyby data (commit `c5e361d`, `Dec 13 09:58`), Solver C's base-peak and secondary-fragment rejection logic was rewritten (changing `b_obs < 0.40 * b_pred` / `d_miss > 6.63` to `b_tot_obs < 0.75 * b_tot_pred` / `d_miss > 4.5` and `2.5`, plus `_observable_species_mask`), yet `src/swarm_controls.py` was never re-executed.
- **Impact:** The 4,200-trial control metrics reported in `STATUS.md` and `results/controls_summary.json` do not validate the final code that produced `results/real_flybys_results.json`. Re-running `src/swarm_controls.py` after fixing FATAL-1 and FATAL-2 is mandatory before re-unblinding.

---

## MINOR Issues

1. **MINOR-1 — Thermodynamic Enthalpy & Plume-to-Ocean Partitioning (`src/thermodynamics.py:21–23, 61–64`, `STATUS.md:27`):**
   - `dh_298 = -253.0 kJ/mol` (`src/thermodynamics.py:22`) is the **gas-phase** $\Delta H^\circ_r$ of $\text{CO}_2(g) + 4\text{H}_2(g) \to \text{CH}_4(g) + 2\text{H}_2\text{O}(l)$ (`-253.02 kJ/mol`), not the **aqueous** $\Delta H^\circ_r(298.15\text{ K}) = -230.2\text{ kJ/mol}$ (introduces a `~5.7 kJ/mol` bias at `373 K`).
   - Setting `m_h2 = f_h2 * 55.508` (`0.175 mol/kg` at `f_h2 = 0.315%`) equates plume gas molar ratio directly to ocean dissolved molality without Henry's-law exsolution/vaporization partitioning (Waite et al. 2017 give `~1–15 mmol/kg`, ~`10–100×` lower). Because `-4 RT ln(m_h2)` carries a stoichiometric factor of 4, this biases $\Delta G_r$ by ~`-40 to -55 kJ/mol` (still strongly exergonic at ~`-125 to -75 kJ/mol`, so the habitability conclusion holds, but the quoted `-172.7 to -121.9 kJ/mol` range is overstated).
   - `STATUS.md:27` reports `P(ΔG_r < -20 kJ/mol) = 1.000` across `T = 273–373 K`, whereas `results/real_flybys_report.md:356, 364, 372` reports `0.9998` at `T = 373 K`.
2. **MINOR-2 — `E21_OSNB` `m/z 44` Has Zero Background Samples (`bg_n_ip = 0`):**
   - Raw `E21_OSNB` extraction yields `m/z 44: plume_cnt=61, plume_n_ip=431, bg_cnt=0, bg_n_ip=0`, so `E21_OSNB` `CO2` (`0.117%`, `Z = 53.41`) has no background subtraction. Should be explicitly disclosed in `GRIEF.md`.
3. **MINOR-3 — Packaging, Dead Code, and `FREEZE.md` Spec Drift:**
   - Bare `.venv/bin/pytest` fails with `ModuleNotFoundError: No module named 'src'`; add `pyproject.toml` (`[tool.pytest.ini_options] pythonpath = ["."]`) so both `pytest` and `python -m pytest` work out of the box.
   - Remove dead stub `_poisson_nll_and_grad` (`src/solvers.py:266–290`).
   - `FREEZE.md:31` mentions filtering `TARGET` containing `ENCELADUS`, which `src/pds_io.py` does not check; `FREEZE.md:43` header says `22 Species` while the table/code have `23`.

---

## Summary of Required Actions for R2
1. Fix `C1/C2` empirical gain calibration and nominal fallback in `src/pds_io.py` + add a permanent pytest regression test covering realistic Cassini `C1/C2 ~ 4,000–5,000` gain ratios.
2. Fix `L-BFGS-B` variable scaling and convergence verification in `src/solvers.py:solve_bayesian_physics` + add a permanent pytest regression test verifying `nll(free_alpha) <= nll(alpha=0) + prior(0)` and `res_full.success`.
3. Fix `dh_298 = -230.2` in `src/thermodynamics.py` and either incorporate/bracket Henry's-law exsolution partitioning or explicitly bound the plume-to-ocean molality assumption.
4. Re-run the full 4,200-trial `src/swarm_controls.py`, commit updated `results/controls_summary.json`, then re-unblind `src/unblind_real.py`, regenerate `results/real_flybys_report.md`, update `GRIEF.md`/`STATUS.md`, and re-verify fresh-clone reproducibility.
