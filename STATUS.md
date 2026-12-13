# STATUS.md — Blind Enceladus Plume INMS Reanalysis (R2 Revised)

**Last Updated (UTC):** 2026-12-13T15:53:00Z
**Phase:** R2 REVISED & VERIFIED — All 3 FATAL + 3 MINOR `REFEREE_R1.md` issues fixed, full 4,200-trial control swarm re-run on HEAD (`ALL_GATES_PASSED = True`), real NASA PDS spectra re-unblinded, `19/19` bare pytest passing, clean fresh-clone exact reproducibility verified.

## Progress Checklist
- [x] Workspace & `.venv` initialized (`numpy 2.5.5`, `scipy 1.18.1`, `pytest 9.2.0`) + `pyproject.toml` for bare `pytest`
- [x] Official NASA PDS `2004001_CAL_05.CSV` + 7 NIST Chemistry WebBook JCAMP-DX spectra downloaded
- [x] `FREEZE.md` written & committed BEFORE touching any real PDS flyby CSV (header typo `22->23` fixed)
- [x] 3 independent deconvolution solvers implemented (`SolverA_NNLS`, `SolverB_LASSO_Bootstrap`, `SolverC_Bayesian_Physics`)
- [x] **R1 FATAL-1 fixed:** Empirical `C1/C2` gain calibration (`sum(C1_dt)/sum(C2)` over `5000<=C1<=35000, C2>=1`, fallback `4500.0`) + `TARGET` filter; `chi2_red` collapsed `6x–10x` (`14–22 -> 2.26–2.96`) on E7–E18 CSN
- [x] **R1 FATAL-2 fixed:** Scaled `L-BFGS-B` (`x_j/scale_j`, `alpha/0.01`); `opt_success=True` and strict `nll_free <= nll_fix0 + prior(0)` on all 9/9 real flyby/mode spectra
- [x] **R1 FATAL-3 fixed:** Full 4,200-trial Swarm-the-Nulls campaign re-run on exact HEAD code (`results/controls_summary.json`, `ALL_GATES_PASSED = True`)
- [x] **R1 MINOR-1/2/3 fixed:** Aqueous `ΔH°_r = -230.2 kJ/mol` + Henry's-law `volatile_partition=0.03` bracketing, `E21_OSNB` `m/z 44` `bg_n_ip=0` disclosed, dead stub removed, `pyproject.toml` added
- [x] 11 real bugs converted into permanent pytest regression tests (`19/19` passing under bare `.venv/bin/pytest`)
- [x] Clean fresh-clone rerun verifying exact numerical reproducibility (`rel_tol=1e-12`)

## Key Quantitative Summary (R2 Final)
- **Controls (`4,200` trials on HEAD, Solver C winning):**
  - Gate 1 (2,000 injections): `10/10` unblended species passed (`ALL_GATES_PASSED = True`).
  - Gate 2 (2,000 nulls): BG-only max FPR = `0.1%` (`<= 1.0%`); Scrambled-channel multi-fragment max FPR = `1.0%` (`<= 1.0%`: `H2S 0.0%, PH3 0.0%, CH3OH 0.3%, C2H2 1.0%, C2H6 0.0%, C3H8 0.0%, C4H6 0.3%, C4H10 0.3%, C6H6 0.6%`), single-peak `HCN` = `3.0%` (`<= 3.0%`).
  - Gate 3 (200 Ti-wall H2 ensembles, true native `H2 = 0`): Solver C unbiased (`median = -0.002%`, wall slope `Z = 16.26`, `90%` `UL95 < 0.30%`), vs naive Solvers A (`+1.71%`) & B (`+1.63%`).
- **Unblinded Real NASA PDS Flybys (`CO-S-INMS-3-L1A-U-V1.0`, 9/9 `opt_success=True`):**
  - **Empirical `C1/C2` gains:** `E3: 4,028`, `E5: 4,336`, `E7: 4,289`, `E14: 5,420`, `E17: 5,420`, `E18: 4,504`, `E21: 4,559`.
  - **Reduced deviance (`chi2_red`):** `E2: 1.38`, `E3: 2.00`, `E7: 2.38`, `E14: 2.96`, `E17: 2.44`, `E18: 2.26`, `E21_OSNB: 3.85`, `E5: 11.71`, `E21_CSN: 12.44`.
  - **Ti-wall H2 artifact:** CSN apparent `H2/H2O` climbs from `0.00%` (E14) / `0.88%–1.58%` (E17/E7/E18) / `2.90%` (E21) to `21.45%` (E3) and `51.25%` (E5) (`slope_z = 53.8σ`). Wall-free **`E21_OSNB`** yields **`H2/H2O = 0.315%` (`95% CI: [0.150%, 0.506%]`, `Z = 3.48`)**, `9.2×` lower than same-flyby `E21_CSN` (`2.90%`).
  - **Confirmed slow-flyby (`E7/E14/E17/E18/E21` CSN) detections:** `CO2` (`0.44%–0.85%`, median `0.585%`, `Z = 62.6–82.6`), `CH4` (`0.105%–0.190%`, median `0.121%`, `Z = 29.3–36.6`), combined mass-28 `CO+N2` (`0.33%–2.01%`, `Z = 7.2–25.5`, degenerate), `C2H2` (`0.026%–0.060%`, `Z = 3.4–10.6` in E7–E18), `C3H6` (`0.003%–0.020%`, `Z = 4.6–13.4`), blended `HCN+C2H3+` (`0.074%–0.318%`, `Z = 3.6–8.3`, caveat in `GRIEF.md`).
  - **Tentative / Non-detections & 95% Upper Limits:** `NH3` (`0.00%–0.13%`, `Z <= 2.4` in slow flybys — below 3% H2O-m/z-17 calibration floor), `H2S < 5 ppm` (E18, `Z <= 0.4` all flybys), `PH3 < 6 ppm` (E18, `Z <= 1.8` all flybys), `CH3OH < 14–31 ppm` in E7–E18 (`Z <= 2.9`; unconfirmed single-flyby `48 ppm`, `Z = 4.6` in E21 only).
  - **Methanogenesis chemical disequilibrium (`E21_OSNB` `H2 = 0.315%`, slow-CSN median `CO2 = 0.585%`, `CH4 = 0.121%`, aqueous `ΔH°_r = -230.2 kJ/mol`):**
    - Direct plume molality (`vp = 1.0`, upper bound): `ΔG_r = -169.7 kJ/mol` (`273 K, pH 9`) to `-126.1 kJ/mol` (`373 K, pH 11`), `P(ΔG_r < -20) = 0.9998` at `373 K, pH 11`.
    - Henry's-law ocean-partitioned (`vp = 0.03`, `m_H2 ≈ 5.2 mmol/kg`): **`ΔG_r = -145.8 kJ/mol` (`273 K, pH 9`) to `-93.5 kJ/mol` (`373 K, pH 11`)**, `P(ΔG_r < -20) = 0.9998` at `373 K, pH 11`.
