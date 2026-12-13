# GRIEF.md — Harsh Referee Attack & Full Disclosure of Weaknesses (R2 Revised)

This document attacks our own unblinded Cassini INMS Enceladus plume results as the harshest possible peer referee would. Every defect found in controls, unblinding, and R1 blind referee audit (`REFEREE_R1.md`) is either fixed (with permanent pytest regression tests) or explicitly disclosed below.

---

## Grief 1: Apparent `HCN` (`0.074%–0.318%`) Is Partially Blended With `C2H3+` (`m/z 27`)
- **Attack:** Solver C detects `m/z 27` (`HCN`) at `Z = 3.6–8.3` in E7–E21 (`0.074%–0.092%` in E14/E17/E18, `0.246%` in E21, `0.318%` in E7). However, `HCN` is effectively a single-peak species (`m/z 27 = 1.00`, `m/z 26 = 0.021`), and unmodeled heavy-organic/macromolecular cracking can produce `C2H3+` (`m/z 27`).
- **Verdict:** **DISCLOSED.** Slow-flyby `0.07%–0.32%` must be interpreted as a **blended `HCN + C2H3+` upper-bound detection**, NOT an unambiguous pure-HCN measurement.

## Grief 2: Wall-Free `E21_OSNB` `H2` (`0.315%`, `Z = 3.48`) Hinges on OSNB Cracking & Ram-Beaming Calibration
- **Attack:** In `E21_OSNB` (the only wall-free measurement), `m/z 2` rate is `0.993 counts/IP`, of which `71%` (`0.708 counts/IP`) is attributed to `H2O -> H2+` electron-impact cracking (`0.00940` from CS `2004001_CAL_05.CSV`). A `+20%` difference between OSNB and CS `H2O` cracking at `m/z 2` would halve inferred `H2/H2O` to `~0.16%`. Conversely, because `H2` has a much higher thermal velocity than `H2O`, OSNB ram-beaming suppresses `H2` relative to `H2O`, meaning CS sensitivities *underestimate* true OSNB `H2/H2O` (ram-corrected values are higher, ~0.4%–1.4%).
- **Verdict:** **DISCLOSED.** Our raw OSNB value `0.315% [0.150%, 0.506%]` (`Z = 3.48`) is a conservative lower-bound estimate using CS sensitivities; it is `9.2×` lower than `E21_CSN` (`2.90%`) in the exact same 120-second window, proving CSN `m/z 2` is heavily contaminated by Ti-wall $\text{H}_2\text{O} \to \text{H}_2$ production.

## Grief 3: `E21_OSNB` `m/z 44` (`CO2 = 0.117%`, `Z = 53.4`) Has Zero Background Samples (`bg_n_ip = 0`)
- **Attack:** In `E21_OSNB`, the targeted 4-channel scan (`m/z 2, 18, 28, 44`) recorded `61` counts over `431` IPs at `m/z 44` inside `|TIME_CA| <= 60 s`, but `0` IPs in the `300–900 s` background window (`bg_n_ip = 0`). Thus `E21_OSNB` `CO2` (`0.117%`) has **no background subtraction** and is ~5× lower than `E21_CSN` (`0.548%`) due to OSNB beaming geometry and absence of antechamber ice-grain vaporization.
- **Verdict:** **DISCLOSED.** For thermodynamic disequilibrium calculations, we anchor `CO2` and `CH4` on the background-subtracted slow-CSN medians (`CO2 = 0.585%`, `CH4 = 0.121%`), NOT on `E21_OSNB` `m/z 44`.

## Grief 4: `NH3` Collapses to Non-Detection (`Z = 0.0–2.4`) Once `C1/C2` Gain Is Fixed
- **Attack:** In R1 (prior to fixing FATAL-1), a broken `C1/C2` gain (`1500` vs true `4,028–5,420`) slashed `m/z 18` by `2.2×–2.9×` and created a fake `1.1%–1.8%` (`Z = 12–20`) `NH3` detection. After fixing `C1/C2` calibration, `chi2_red` in E7/E14/E17/E18 collapsed by `6×–10×` (from `14–22` down to **`2.26–2.96`**!), and `NH3/H2O` dropped to `0.00%–0.13%` (`Z = 0.0–2.4` in E7–E21 CSN).
- **Verdict:** **DISCLOSED & CORRECTED.** Because `H2O`'s `m/z 17` fragment is `20.74%` of `m/z 18`, our 3% calibration uncertainty floor (`eps_sys = 0.03`) masks `NH3` below `~0.3%` in CSN spectra; we therefore report `NH3` as **unconfirmed / tentative (`0.09%–0.13%`, `Z <= 2.4`)** in slow flybys (and `1.21%` in fast E5 only, where `chi2_red = 11.7`).

## Grief 5: Residual Overdispersion in Deepest Passes (`E5_CSN chi2_red = 11.7`, `E21_CSN chi2_red = 12.4`) & `CH3OH` Single-Flyby Signal
- **Attack:** While E2/E3/E7/E14/E17/E18 now achieve clean fits (`chi2_red = 1.38–2.96`), the two lowest-altitude dives (`E5` at 29 km, `E21` at 49 km) still show `chi2_red = 11.7–12.4` due to dense ice-grain impacts and unmodeled heavy organics. `CH3OH` reaches `Z = 4.6` (`0.0048%`) in `E21_CSN` alone, while remaining a non-detection (`Z <= 2.9`) in E7/E14/E17/E18.
- **Verdict:** **DISCLOSED.** Under our pre-registered criteria (`FREEZE.md` Section 5: `Z >= 5.0` or `Z >= 4.0` in `>= 2` slow flybys), `CH3OH` is **NOT** a confirmed detection (reported as 95% UL `< 14–31 ppm` in E7–E18, tentative `48 ppm` in E21 only).

## Grief 6: Linear Ti-Wall Regression Fails (`chi2_red = 110.3`) & Mass-28 (`CO` vs `N2`) Remains Degenerate
- **Attack:** CSN `H2/H2O` rises nonlinearly with flyby velocity (`0.00%` E14 -> `0.88%–1.58%` E17/E7/E18 -> `2.90%` E21 -> `21.45%` E3 -> `51.25%` E5, `slope_z = 53.8σ`, `chi2_red = 110.3`), proving nonlinear Ti-wall kinetics + evolving wall oxidation state. Mass-28 `CO` vs `N2` remains 99.97% collinear (`κ = 111.1`), so only the combined `CO + N2` budget (`0.33%–2.01%` in E7–E21) is robust.
- **Verdict:** **DISCLOSED.**

## Grief 7: Exergonic Methanogenesis Is Habitability, NOT a Biosignature; Plume-to-Ocean Partitioning Uncertainty
- **Attack:** Equating plume molar ratios directly to ocean molality (`volatile_partition = 1.0`) overstates dissolved `H2` by `10×–100×` relative to Henry's-law exsolution models (`m_H2 ~ 1–15 mmol/kg`), biasing `ΔG_r` by ~`25–35 kJ/mol`.
- **Verdict:** **FIXED & DISCLOSED.** `src/thermodynamics.py` now uses the exact aqueous $\Delta H^\circ_r(298.15\text{ K}) = -230.2\text{ kJ/mol}$ and brackets BOTH direct plume molality (`ΔG_r = -169.7` to `-126.1 kJ/mol`) and Henry's-law ocean partitioning (`volatile_partition = 0.03`, `m_H2 ≈ 5.2 mmol/kg`: **`ΔG_r = -145.8` to `-93.5 kJ/mol`**, `P(ΔG_r < -20) = 0.9998` at `373 K, pH 11`). Even under conservative partitioning, methanogenesis is strongly exergonic — confirming **metabolic habitability**, not proof of biology.

## Grief 8: All 11 Bugs Caught Across Controls, Unblinding, Fresh-Clone & R1 Referee (All Fixed & Regression-Tested)
Every single bug discovered is locked into permanent pytest regression tests (`19/19` passing under bare `.venv/bin/pytest` via `pyproject.toml`):
1. Single-channel spike falsely triggering multi-fragment organics (`C6H6` 7.2% scrambled-null FPR).
2. Half-normal rectification bias in `sum(max(0, resid))` across secondary channels.
3. Missing base-peak consistency check (Trial 7: `m/z 77` spike with empty `m/z 78` gave `Z_C6H6 = 16.93`).
4. PDS3 `L1A_05` lowercase column headers, `mass_per_charge`, and `time_ca` in milliseconds (`ms`).
5. `E21_OSNB` 4-channel targeted scan (`m/z 2, 18, 28, 44`) dropped by `valid_mask.sum() < 5`.
6. Overlapping `CO` (`m/z 28`) residual zeroing out `CO2`'s `80 sigma` detection in E18/E21.
7. Unobserved species floating on partial-mass scans (`E21_OSNB`), collapsing `Z_H2` to `0.0`.
8. Non-deterministic Python built-in `hash(key)` PRNG seeding caught by fresh-clone rerun (fixed with `hashlib.sha256`).
9. **R1 FATAL-1:** Broken `C1/C2` gain calibration (`2000<=C1<=12000, C2>=5` impossible at true gain ~4,500; fallback `1500` slashed `m/z 18` by `2.2×–2.9×`). Fixed with dead-time-corrected ratio-of-sums over `5000<=C1<=35000, C2>=1` + nominal fallback `4500.0` + `TARGET` filter.
10. **R1 FATAL-2:** Unscaled `L-BFGS-B` Hessian ill-conditioning (`10^14`) causing `success=False` and `nll(free_alpha) > nll(alpha=0)` by `+80` to `+140`. Fixed with characteristic variable scaling (`x_j / scale_j`, `alpha / 0.01`); now `opt_success=True` and strict monotonicity on 9/9 real spectra.
11. **R1 MINOR-1:** Gas-phase `dh_298 = -253.0` replaced with aqueous `-230.2 kJ/mol` + Henry's-law `volatile_partition` bracketing.
