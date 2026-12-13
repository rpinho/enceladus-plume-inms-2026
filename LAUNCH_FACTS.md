# LAUNCH_FACTS.md — Verified Release Facts Sheet

**Repository:** https://github.com/rpinho/enceladus-plume-inms-2026  
**Zenodo DOI:** https://doi.org/10.5281/zenodo.25159210 (Concept DOI: `10.5281/zenodo.25159209`)  
**Status:** Independent blind CLEAN_ROOM referee R2 `VERDICT: ACCEPT` (`REFEREE_R2.md`). Not externally peer-reviewed.  
**AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing performed by AI agents; numbers reproduced from a fresh clone. Not externally peer-reviewed.

---

## 1. Dataset & Protocol
- **Archive:** NASA PDS Planetary Plasma Interactions (PPI) Node, `CO-S-INMS-3-L1A-U-V1.0` (*Cassini S INMS Level 1A Extracted Data V1.0*).
- **Calibration & Reference Spectra:** Official NASA PDS `2004001_CAL_05.CSV` + 7 NIST Chemistry WebBook (SRD 69) 70 eV EI JCAMP-DX spectra (`H2S`, `PH3`, `CH3OH`, `CH2O`, `C3H6`, `C4H10`, `O2`), bundled in `data/calib/` and `data/nist/`.
- **Flybys Unblinded (8 flybys, 9 spectra):** `E2_CSN`, `E3_CSN`, `E5_CSN`, `E7_CSN`, `E14_CSN`, `E17_CSN`, `E18_CSN`, `E21_CSN`, and wall-free `E21_OSNB` (7.4–17.7 km/s).
- **Pre-Registration:** `FREEZE.md` locked prior to downloading or inspecting any real Cassini INMS flyby CSV rows; hard code guard in `src/unblind_real.py` refuses to unblind unless all 4,200 control trials pass (`ALL_GATES_PASSED = True`).

## 2. Pre-Unblinding Control Swarm (4,200 Trials on HEAD)
- **Gate 1 (2,000 synthetic injections):** `10/10` unblended species passed (`97.9%–100.0%` recovery at injected SNR ≥ 6; `1.8%–6.8%` median relative error; `0.0%` `CO→N2` and `H2S→PH3` crosstalk).
- **Gate 2 (2,000 nulls — 1,000 background-only + 1,000 scrambled-channel):** Background-only max FPR = `0.1%` (gate ≤ 1.0%); scrambled-channel multi-fragment max FPR = `1.0%` (gate ≤ 1.0%), single-peak `HCN` = `3.0%` (gate ≤ 3.0%).
- **Gate 3 (200 Ti-wall `H2` multi-flyby ensembles, true native `H2 = 0`):** Solver C unbiased (`median native H2 = -0.002%`, wall slope `Z = 16.26`, `90.0%` `UL95 < 0.30%`), vs naive Solvers A (`+1.71%`) and B (`+1.63%`).
- **Regression Suite:** `19/19` pytest tests passing under bare `pytest` (`pyproject.toml`), including 11 regression tests locking every bug found during controls, unblinding, fresh-clone checks, and R1 refereeing.

## 3. Verified Unblinded Results (R2 Final)
- **Empirical `C1/C2` detector gain calibration:** `E3: 4,028`, `E5: 4,336`, `E7: 4,289`, `E14: 5,420`, `E17: 5,420`, `E18: 4,504`, `E21: 4,559` (nominal fallback `4,500.0`). Reduced deviance `chi2_red = 1.38–2.96` on `E2/E3/E7/E14/E17/E18`, `3.85` on `E21_OSNB`, `11.71–12.44` on deepest passes `E5_CSN` and `E21_CSN`.
- **Ti-wall `H2` artifact:** Closed-source (`CSN`) apparent `H2/H2O` climbs steeply with flyby velocity from `0.00%` (E14) / `0.88%–1.58%` (E17/E7/E18) / `2.90%` (E21) to `21.45%` (E3, 14.4 km/s) and `51.25%` (E5, 17.7 km/s) (`slope_z = 53.8σ`).
- **Wall-free native `H2` (`E21_OSNB`):** **`H2/H2O = 0.315%` (`95% CI: [0.150%, 0.506%]`, `Z = 3.48`)**, `9.2×` lower than `E21_CSN` (`2.90%`) in the exact same 120-second closest-approach window.
- **Confirmed slow-flyby (`E7/E14/E17/E18/E21` CSN) constituents:**
  - `CO2`: `0.44%–0.85%` (median `0.585%`, `Z = 62.6–82.6`)
  - `CH4`: `0.105%–0.190%` (median `0.121%`, `Z = 29.3–36.6`)
  - Combined mass-28 `CO + N2`: `0.33%–2.01%` (`Z = 7.2–25.5`; mass-28 remains 99.97% collinear, κ = 111.1)
  - `C2H2`: `0.026%–0.060%` (`Z = 3.4–10.6` in E7–E18)
  - `C3H6`: `0.003%–0.020%` (`Z = 4.6–13.4`)
  - Blended `HCN + C2H3+`: `0.074%–0.318%` (`Z = 3.6–8.3`; upper-bound blended detection, see `GRIEF.md`)
- **Non-detections & 95% profile-likelihood upper limits:**
  - `NH3`: unconfirmed / tentative (`0.00%–0.13%`, `Z <= 2.4` in slow flybys — masked below ~0.3% by the 3% `H2O` `m/z 17` calibration floor)
  - `H2S`: `< 5 ppm` (E18 95% UL; `Z <= 0.4` across all flybys)
  - `PH3`: `< 6 ppm` (E18 95% UL; `Z <= 1.8` across all flybys)
  - `CH3OH`: `< 14–31 ppm` in E7–E18 (`Z <= 2.9`; single-flyby tentative `48 ppm`, `Z = 4.6` in E21 only)
- **Methanogenesis chemical disequilibrium (`CO2(aq) + 4 H2(aq) ⇌ CH4(aq) + 2 H2O(l)`):**
  - Anchored on `E21_OSNB` `H2 = 0.315%` and slow-CSN medians `CO2 = 0.585%`, `CH4 = 0.121%`, with aqueous `ΔH°_r(298.15 K) = -230.2 kJ/mol`.
  - Direct plume molality (`vp = 1.0`, upper bound): `ΔG_r = -169.7 kJ/mol` (`273 K, pH 9`) to `-126.1 kJ/mol` (`373 K, pH 11`), `P(ΔG_r < -20 kJ/mol) = 0.9998` at `373 K, pH 11`.
  - Henry's-law ocean-partitioned (`vp = 0.03`, `m_H2 ≈ 5.24 mmol/kg`): **`ΔG_r = -145.8 kJ/mol` (`273 K, pH 9`) to `-93.5 kJ/mol` (`373 K, pH 11`)**, `P(ΔG_r < -20 kJ/mol) = 0.9998` at `373 K, pH 11`.
  - **Scientific scope:** Confirms strong **metabolic habitability** (chemical energy available for methanogenesis), **not** a biosignature or proof of life.
