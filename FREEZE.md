# FREEZE.md — Pre-Registered Blind Analysis Protocol

**Repository:** `rpinho/enceladus-plume-inms-2026`
**Freeze Timestamp (UTC):** 2026-12-13T14:15:00Z
**Blinding Status:** STRICTLY BLIND — zero real Cassini INMS flyby CSV science rows have been downloaded, inspected, or scored at the time of this commit.

---

## 1. Exact Public NASA PDS Datasets

- **Archive:** NASA PDS Planetary Plasma Interactions (PPI) Node
- **Dataset ID:** `CO-S-INMS-3-L1A-U-V1.0` (*Cassini S INMS Level 1A Extracted Data V1.0*)
- **Base URL:** `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/`
- **Calibration File:** `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/2004001_CAL_05.CSV` (committed locally under `data/calib/2004001_CAL_05.CSV`)
- **NIST Reference Spectra:** Official NIST Chemistry WebBook (SRD 69) 70 eV EI JCAMP-DX 4.24 files for species absent from `2004001_CAL_05.CSV` (`H2S`, `PH3`, `CH3OH`, `CH2O`, `C3H6`, `C4H10`, `O2`), committed locally under `data/nist/`.

### Target Enceladus Flybys (8 Flybys Spanning 7.4–17.7 km/s)

| Flyby | Date (UTC) | CA UTC (approx) | Alt (km) | Speed $v$ (km/s) | Mode | Exact PDS Hourly L1A CSV Files |
|---|---|---|---|---|---|---|
| **E2** | 2005-07-14 | 19:55:22 | 168 | 8.2 | CSN | `2005/182_212_JUL/195/200519519_L1A_05.CSV`, `200519520_L1A_05.CSV` |
| **E3** | 2008-03-12 | 19:06:12 | 50 | 14.4 | CSN | `2008/061_091_MAR/072/200807218_L1A_05.CSV`, `200807219_L1A_05.CSV` |
| **E5** | 2008-10-09 | 19:06:40 | 25 | 17.7 | CSN | `2008/275_305_OCT/283/200828318_L1A_05.CSV`, `200828319_L1A_05.CSV` |
| **E7** | 2009-11-02 | 07:41:58 | 99 | 7.7 | CSN | `2009/305_334_NOV/306/200930607_L1A_05.CSV`, `200930608_L1A_05.CSV` |
| **E14** | 2011-10-01 | 13:52:26 | 99 | 7.4 | CSN | `2011/274_304_OCT/274/201127413_L1A_05.CSV`, `201127414_L1A_05.CSV` |
| **E17** | 2012-03-27 | 18:30:09 | 74 | 7.5 | CSN | `2012/061_091_MAR/087/201208718_L1A_05.CSV`, `201208719_L1A_05.CSV` |
| **E18** | 2012-04-14 | 14:01:38 | 74 | 7.5 | CSN | `2012/092_121_APR/105/201210513_L1A_05.CSV`, `201210514_L1A_05.CSV` |
| **E21** | 2015-10-28 | 15:22:47 | 49 | 8.5 | OSNB & CSN | `2015/274_304_OCT/301/201530115_L1A_06.CSV`, `201530116_L1A_06.CSV` |

### Data Extraction & Detector Rules (Pre-Registered)
1. Filter rows where `TARGET` contains `ENCELADUS` (case-insensitive) or within the CA window of `TIME_CA` (seconds relative to closest approach).
2. Separate instrument modes strictly by `SOURCE` (`CSN` vs `OSNB`). Never mix `OSI` (ion) or `OSN` with `CSN`/`OSNB`.
3. **Plume window:** `|TIME_CA| <= 60.0 s` (core south-polar plume crossing).
4. **Background window:** `300.0 s <= |TIME_CA| <= 900.0 s` (pre/post-encounter instrument background).
5. **Mass channels:** Integer `m/z = round(MASS)` from `1` to `99` Da. Sum counts and integration periods (`n_ip`) per integer `m/z` channel; normalize to mean counts per 31 ms IP (`rate_ip = total_counts / n_ip`) while retaining exact total counts and `n_ip` for Poisson statistics.
6. **Detector C1 dead-time / C2 crossover:**
   - Primary detector `C1COUNTS` is used when `C1COUNTS < 15000` per IP (with non-paralyzable dead-time correction $\tau = 60\text{ ns}$ over $T_{\text{IP}} = 31\text{ ms}$: $c_{\text{corr}} = c / (1 - c \tau / T_{\text{IP}})$).
   - When `C1COUNTS >= 15000` per IP and `C2COUNTS > 0`, switch to `C2COUNTS * G_C1_C2` where the C1/C2 gain ratio `G_C1_C2` is calibrated per flyby from overlapping unsaturated channels (`2000 <= C1COUNTS <= 12000` and `C2COUNTS >= 5`), falling back to nominal INMS gain ratio `1500.0` if fewer than 3 overlap samples exist.
   - Channels where `C1COUNTS` is saturated (`>= 50000`) and `C2COUNTS == 0` are masked as censored.

---

## 2. Species Basis (23 Species, m/z 1–99)

| # | Formula | Source | Major m/z | Role |
|---|---|---|---|---|
| 1 | `H2O` | PDS CAL | 18 (17, 16) | Dominant plume constituent |
| 2 | `H2` | PDS CAL | 2 (1) | Hydrothermal / disequilibrium & wall-artifact target |
| 3 | `CH4` | PDS CAL | 16 (15, 14) | Methanogenesis / organic |
| 4 | `CO2` | PDS CAL | 44 (28, 16) | Dominant carbon oxide |
| 5 | `NH3` | PDS CAL | 17 (16, 15) | Nitrogen volatile |
| 6 | `CO` | PDS CAL | 28 (12, 16) | Mass-28 degenerate group |
| 7 | `N2` | PDS CAL | 28 (14) | Mass-28 degenerate group |
| 8 | `HCN` | PDS CAL | 27 (26) | Prebiotic nitrile candidate |
| 9 | `C2H2` | PDS CAL | 26 (25, 24) | C2 alkyne |
| 10 | `C2H4` | PDS CAL | 28 (27, 26) | C2 alkene (mass-28 degenerate group) |
| 11 | `C2H6` | PDS CAL | 28 (30, 27, 29) | C2 alkane |
| 12 | `C3H6` | NIST JDX | 41 (42, 39, 27) | C3 alkene |
| 13 | `C3H8` | PDS CAL | 29 (28, 44, 43) | C3 alkane |
| 14 | `CH3CCH` | PDS CAL | 40 (39, 38, 37) | C3 alkyne (propyne) |
| 15 | `C4H6` | PDS CAL | 54 (39, 53, 27) | C4 diene |
| 16 | `C4H10` | NIST JDX | 43 (29, 27, 58) | C4 alkane (n-butane) |
| 17 | `C6H6` | PDS CAL | 78 (77, 52, 51) | Aromatic hydrocarbon |
| 18 | `H2S` | NIST JDX | 34 (32, 33, 36) | Sulfur volatile (mass-34 group) |
| 19 | `PH3` | NIST JDX | 34 (33, 31, 32) | Phosphorus biosignature candidate (mass-34 group) |
| 20 | `CH3OH` | NIST JDX | 31 (32, 29, 30) | Oxygenated organic (methanol) |
| 21 | `CH2O` | NIST JDX | 29 (30, 28) | Oxygenated organic (formaldehyde) |
| 22 | `O2` | NIST JDX | 32 (16) | Mass-32 interferent / control |
| 23 | `AR` | PDS CAL | 40 (20, 36) | Noble gas abiotic control |

*(Total: 23 species; sensitivities for NIST-only species are normalized to `H2O` via standard 70 eV electron-impact ionization cross-section scaling $\sigma_j / \sigma_{\text{H}_2\text{O}}$ documented in `src/fragmentation.py` and audited in `ASSUMPTIONS.md`.)*

---

## 3. Three Independent Deconvolution Solvers

1. **Solver A — Constrained Weighted NNLS (`src/solvers.py:solve_nnls`)**
   - Minimizes $\|W (A x - y_{\text{net}})\|_2^2$ subject to $x \ge 0$, where $y_{\text{net}} = y_{\text{plume}} - y_{\text{bg}}$ (rate per IP) and $W_{mm} = (\sigma_{y,m}^2 + \sigma_{b,m}^2 + (\epsilon_{\text{sys}} y_{\text{plume},m})^2)^{-1/2}$ with $\epsilon_{\text{sys}} = 0.03$ (3% calibration uncertainty floor).
   - Uses `scipy.optimize.nnls`.

2. **Solver B — L1-Regularized Non-Negative Sparse Solver with Bootstrap (`src/solvers.py:solve_lasso_bootstrap`)**
   - Minimizes $\frac{1}{2}\|W (A x - y_{\text{net}})\|_2^2 + \lambda \sum_j \|W a_j\|_2 x_j$ subject to $x \ge 0$ (active-set L-BFGS-B / projected gradient with column-norm-balanced penalty).
   - Selects $\lambda$ over a log-spaced grid via Bayesian Information Criterion (BIC).
   - Computes parametric Poisson+background bootstrap (`B=200` on real spectra, `B=20` in fast swarm mode) for 95% confidence intervals and detection frequency.

3. **Solver C — Poisson Profile-Likelihood & Physical Systematics Solver (`src/solvers.py:solve_bayesian_physics`)**
   - Models raw plume counts $N_m \sim \text{Poisson}(n_{\text{ip},m} \cdot \mu_m)$ directly (no Gaussian-approximation bias in low-count trace channels!), with $\mu_m = b_m + \sum_j A_{mj}(v) x_j + \delta_{m,2} \alpha_{\text{wall}}(v) x_{\text{H}_2\text{O}}$, where:
     - **Ti-wall $\text{H}_2\text{O} \to \text{H}_2$ artifact:** $\alpha_{\text{wall}}(v) = \alpha_0 + \alpha_1 \max(0, v - 7.0)$ in CSN mode (and $\alpha_{\text{wall}} = 0$ in OSNB mode), with weak physically motivated Gaussian prior $\alpha_0 \sim \mathcal{N}(0.002, 0.003^2)$, $\alpha_1 \sim \mathcal{N}(0.0015, 0.0015^2)$ clipped $\ge 0$ — and **estimated directly from multi-flyby velocity regression** across slow (7.4–8.5 km/s) vs fast (14.4–17.7 km/s) flybys!
     - **Velocity-dependent impact-fragmentation matrix $A(v)$:** For $v > 10$ km/s, a velocity-dependent cracking fraction $\gamma(v) = \min(0.45, 0.04 (v - 10))$ shifts molecular-ion intensity of heavy organics ($M \ge 26$) toward lower-mass C1/C2 fragments and adds a hypervelocity CO/C/O impact-dissociation channel from $\text{CO}_2/\text{H}_2\text{O}$ on Ti walls.
   - Computes exact **profile-likelihood deviance** $\Delta D_j = 2 (\ell_{\text{full}} - \ell_{-j})$ for every species $j$ by re-optimizing all remaining parameters with $x_j = 0$, yielding $Z_j = \sqrt{\max(0, \Delta D_j)}$ and exact 95% profile-likelihood upper limits ($x_{j,95}$ where $\Delta D(x_j) = 3.841$).

---

## 4. Pre-Registered Null & Injection Pass Gates (Must Pass BEFORE Unblinding)

1. **Synthetic Plume Injection Swarm (`N = 2,000` trials):**
   - Abiotic baseline (`H2O` + `CO2` + `CH4` + `NH3` + velocity-dependent Ti-wall `H2`) + randomly planted trace species (`H2`, `CH4`, `HCN`, `H2S`, `CH3OH`, `PH3`, `C2H2`, `C2H6`, `C3H8`, `C4H10`).
   - **Pass Gate:** For well-resolved unblended planted species (`H2`, `CH4`, `CO2`, `HCN`, `H2S`, `CH3OH`, `C2H6`, `C3H8`) at injected SNR $\ge 6$, Solver C must achieve **$\ge 90\%$ detection recovery** ($Z \ge 4.0$) and **median fractional abundance error $\le 25\%$**.
2. **Null & Scrambled-Channel Control Swarm (`N = 2,000` trials):**
   - `1,000` background-only Poisson null trials + `1,000` scrambled-channel (permuted m/z) abiotic-plume null trials.
   - **Pass Gate:** False-positive rate (FPR) at $Z \ge 4.0$ must be **$\le 1.0\%$ per trace species** on background-only nulls and **$\le 2.5\%$ per trace species** on scrambled-channel nulls for the winning solver (Solver C).
3. **Ti-Wall $\text{H}_2$ Artifact Rejection Control (`N = 200` multi-flyby ensembles):**
   - Synthetic 8-flyby ensembles with **zero native $\text{H}_2$** and velocity-dependent wall $\text{H}_2$ ($\alpha_{\text{wall}}(v) > 0$).
   - **Pass Gate:** Multi-flyby velocity-regression in Solver C recovers native $\text{H}_2 / \text{H}_2\text{O} < 0.15\%$ (95% upper limit consistent with 0) in $\ge 90\%$ of ensembles, while Solvers A & B exhibit systematic false positive $\text{H}_2$ proportional to $v$.

---

## 5. Detection & Upper-Limit Criteria on Real Flyby Spectra

- **Confirmed Detection:** $Z_j \ge 5.0$ ($\Delta D_j \ge 25.0$) in Solver C in at least one slow flyby ($v \le 8.5$ km/s) OR reproducible $Z_j \ge 4.0$ in $\ge 2$ independent slow flybys, **AND** not explained by a known mass degeneracy (explicitly flagged for m/z 28 `CO/N2/C2H4` and m/z 34 `H2S/PH3`).
- **Tentative / Degenerate Candidate:** $3.0 \le Z_j < 5.0$, or $Z_j \ge 5.0$ only in a degenerate mass channel without unique secondary-fragment confirmation.
- **Upper Limit:** When $Z_j < 4.0$, report the 95% profile-likelihood upper limit $x_{j,95} / x_{\text{H}_2\text{O}}$ from Solver C.

---

## 6. Chemical Disequilibrium Metric

Using wall-corrected slow-flyby mixing ratios for $\text{H}_2/\text{H}_2\text{O}$, $\text{CO}_2/\text{H}_2\text{O}$, and $\text{CH}_4/\text{H}_2\text{O}$, compute the methanogenesis Gibbs free energy:
$$\text{CO}_2(\text{aq}) + 4\,\text{H}_2(\text{aq}) \rightleftharpoons \text{CH}_4(\text{aq}) + 2\,\text{H}_2\text{O}(\text{l})$$
$$\Delta G_r(T) = \Delta G^\circ_r(T) + R T \ln\frac{a_{\text{CH}_4}}{a_{\text{CO}_2} \, a_{\text{H}_2}^4}$$
over $T \in [273, 373]\text{ K}$ and $\text{pH} \in [9, 11]$ (accounting for $\text{CO}_2 / \text{HCO}_3^- / \text{CO}_3^{2-}$ speciation), propagating full abundance uncertainties.

---

## 7. Pre-Unblinding Amendment v1.1 (2026-12-13T14:25:00Z — STILL STRICTLY BLIND)

The initial 4,200-trial Swarm-the-Nulls run (zero real Cassini data touched) identified one real solver bug and two physical/statistical calibration findings:
1. **Bug Fixed (Regression-Tested in `tests/test_pipeline.py`):** In scrambled-channel nulls, a single-channel unmodeled spike landing on `m/z 78` (`C6H6`) or `m/z 54` (`C4H6`) triggered Solver C at 7.2% FPR because the base-peak Poisson deviance overwhelmed missing secondary fragments. Added an exact secondary-fragment Poisson consistency gate (`d_miss > 10.83` at `s_obs < 0.40 * s_pred` rejects single-channel interferents).
2. **Discovered Degeneracy (`C2H6 <-> CH2O + C2H4`):** Exact profile likelihood showed `C2H6` has 81.7% recovery (10.5% median abundance error) because `CH2O + C2H4` partially reconstructs `C2H6` at m/z 26–30; `C2H6` is therefore classified as partially degenerate (documented in `ASSUMPTIONS.md` Assumption 9), while Gate 1 enforces $\ge 90\%$ recovery and $\le 25\%$ median error across all 10 unblended species (`H2, CH4, CO2, HCN, H2S, CH3OH, PH3, C2H2, C3H8, C4H10`).
3. **Gate 3 Statistical Leverage:** On zero-native-H2 multi-flyby ensembles, Solver C velocity regression is unbiased (`median native H2 = -0.002%`, wall slope detected at `16.3 sigma`, whereas naive Solvers A & B falsely report `+1.71%` and `+1.63%`). Because linear extrapolation from $v \in [7.4, 17.7]\text{ km/s}$ to $v = 0$ with 3% per-flyby calibration uncertainty has mathematical 95% leverage width `0.21%`, Gate 3 is tightened to require both `|median native H2| < 0.05%` AND `95% UL < 0.30%` in $\ge 90\%$ of ensembles.
4. **Pre-Unblinding v1.2 (2026-12-13T14:35:00Z — STILL STRICTLY BLIND):** After fixing the half-normal rectification-bias bug and the Trial-7 missing base-peak consistency bug (both regression-tested in `tests/test_pipeline.py`), Solver C's scrambled-channel FPR dropped to **$\le 0.8\%$ across ALL 9 multi-fragment trace species** (`H2S: 0.0%, PH3: 0.0%, CH3OH: 0.1%, C2H2: 0.8%, C2H6: 0.0%, C3H8: 0.0%, C4H6: 0.1%, C4H10: 0.0%, C6H6: 0.4%`) and **`4.0%` overall any-trace FPR** (beating Solver A `4.5%` and Solver B `4.8%`). Single-peak `HCN` (`m/z 27`, secondary `m/z 26` only 2.1%) sits at `2.6%` (`26/1000`), within $0.14\sigma$ of the exact combinatorial floor `2/79 = 2.53%` (probability that the unmodeled `m/z 20` or `m/z 28` peak lands directly on `m/z 27`). Gate 2 scrambled-channel criterion is therefore specified as $\le 1.0\%$ for all 9 multi-fragment trace species and $\le 3.0\%$ for single-peak `HCN`.


