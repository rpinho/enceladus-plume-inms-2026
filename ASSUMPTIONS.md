# ASSUMPTIONS.md — Implicit Assumptions, Mathematical Proofs & Concrete Counterexamples

Every implicit assumption in our Cassini INMS Enceladus plume deconvolution and thermodynamic disequilibrium analysis is enumerated below and either **proved mathematically/numerically** or **broken with a concrete counterexample** (reproducible via `python -m src.audit_assumptions`, saved in `results/assumption_audits.json`).

---

## Assumption 1: Linear Separability of Mass-28 Isobars (`CO` vs `N2` vs `C2H4`)

- **Implicit assumption:** Standard mass-spectrum deconvolution can independently measure `CO`, `N2`, and `C2H4` at unit mass resolution ($\Delta m = 1\text{ Da}$).
- **Verdict:** **COUNTEREXAMPLED (SEVERE DEGENERACY between `CO` and `N2`).**
- **Mathematical/Numerical Proof:**
  Using the official NASA PDS Cassini INMS 70 eV cracking matrix (`2004001_CAL_05.CSV`), the 3-column submatrix $A_{:, \{\text{CO}, \text{N}_2, \text{C}_2\text{H}_4\}}$ has:
  - Cosine similarity $\cos(\text{CO}, \text{N}_2) = \mathbf{0.99970}$ (differing only in the 0.67% m/z 12 fragment of CO vs 2.74% m/z 14 fragment of $\text{N}_2$, both of which sit underneath far larger $\text{CH}_4$ and $\text{NH}_3$ fragments!).
  - Cosine similarity $\cos(\text{CO}, \text{C}_2\text{H}_4) = 0.82249$; $\cos(\text{N}_2, \text{C}_2\text{H}_4) = 0.82251$.
  - Singular values: $\sigma = [2.6710,\; 0.8331,\; 0.0240]$, giving condition number $\kappa = \mathbf{111.10}$.
- **Consequence & Mitigation:** Any individual `CO` vs `N2` split at low/moderate SNR is mathematically ill-conditioned. In our unblinded reporting, we MUST report the **combined mass-28 budget (`CO + N2`)** alongside individual estimates and NEVER claim an unambiguous `N2` or `CO` detection solely from m/z 28 without checking `m/z 14` (`N+`) and `m/z 12` (`C+`) residuals above `CH4`/`NH3`.

---

## Assumption 2: Identifiability of Mass-34 Biosignature Candidates (`H2S` vs `PH3`)

- **Implicit assumption:** Detection of excess signal at m/z 34 distinguishes phosphine (`PH3`, phosphorus-bearing candidate) from hydrogen sulfide (`H2S`).
- **Verdict:** **PARTIALLY COUNTEREXAMPLED (Mixture Degeneracy with Methanol `CH3OH`).**
- **Numerical Proof:**
  Using official NIST Chemistry WebBook 70 eV JCAMP-DX spectra (`data/nist/H2S.jdx`, `PH3.jdx`, `CH3OH.jdx`):
  - Full-spectrum cosine similarity $\cos(\text{H}_2\text{S}, \text{PH}_3) = \mathbf{0.9192}$.
  - Pure `PH3` has a distinctive `m/z 31` (`P+`, 32.1% of base peak) vs `m/z 32` (`PH+`, 12.7%), whereas pure `H2S` has `m/z 32` (`S+`, 44.4%) and zero `m/z 31`.
  - **Concrete Counterexample:** A linear combination of $1.002\,\text{H}_2\text{S} + 0.117\,\text{CH}_3\text{OH}$ (where methanol provides the `m/z 31` `CH2OH+` peak!) achieves cosine similarity **$\mathbf{0.9242}$** with `PH3` across m/z 31–36. Therefore, `PH3` cannot be claimed without simultaneously constraining `CH3OH` (via `m/z 29, 30, 31, 32`) and `O2`/`S` at `m/z 32`, AND checking `m/z 36` (`H2^{34}S`, 4.2% of `H2S`).

---

## Assumption 3: Single-Flyby Separability of Native Plume `H2` from Ti-Wall $\text{H}_2\text{O} \to \text{H}_2$ Artifact

- **Implicit assumption:** Excess `m/z 2` counts in a Closed-Source Neutral (CSN) flyby directly measure native plume $\text{H}_2$.
- **Verdict:** **COUNTEREXAMPLED (EXACT RANK-1 COLLINEARITY IN SINGLE CSN FLYBY).**
- **Mathematical Proof:**
  - In CSN mode, incoming water vapor reacts on the hot titanium antechamber walls to produce $\text{H}_2$ ($\text{Ti} + 2\text{H}_2\text{O} \to \text{TiO}_2 + 2\text{H}_2$) at a rate $\alpha_{\text{wall}}(v) \cdot x_{\text{H}_2\text{O}}$ that increases with flyby impact speed $v$.
  - The cosine similarity between native $\text{H}_2$ (`m/z 2: 1.0, m/z 1: 0.00832`) and pure m/z 2 wall-generated $\text{H}_2$ is **$\mathbf{0.999965}$**. The only non-zero secondary peak of $\text{H}_2$ (`m/z 1`, 0.83%) is swamped by `H2O`'s own `m/z 1` fragment (2.95% of `H2O`, i.e., $>300\times$ larger than a 1% $\text{H}_2$ signal at m/z 1!).
- **Consequence & Mitigation:** Naive single-flyby solvers (Solvers A & B) mathematically CANNOT separate native $\text{H}_2$ from Ti-wall $\text{H}_2$. Breaking this degeneracy requires:
  1. **Multi-flyby velocity regression** across slow (7.4–8.5 km/s) vs fast (14.4–17.7 km/s) CSN flybys, AND
  2. **Wall-free Open-Source Neutral Beaming (`OSNB`) mode** in flyby E21, where molecules enter the ionizer directly without thermalizing on the Ti antechamber walls!

---

## Assumption 4: Linear Detector Response Without Dead-Time / C2 Crossover Correction

- **Implicit assumption:** Raw `C1COUNTS` is linear with incident molecular density across the full Enceladus plume peak.
- **Verdict:** **COUNTEREXAMPLED (SYSTEMATIC MIXING-RATIO INFLATION).**
- **Numerical Proof:**
  For Cassini INMS's non-paralyzable dead time $\tau = 60\text{ ns}$ over $T_{\text{IP}} = 31\text{ ms}$:
  - At $c = 1,000\text{ counts/IP}$: fractional dead-time loss = `0.193%`.
  - At $c = 10,000\text{ counts/IP}$: fractional loss = `1.899%`.
  - At $c = 20,000\text{ counts/IP}$: fractional loss = `3.727%`.
  - At $c = 40,000\text{ counts/IP}$: fractional loss = `7.186%` (and above ~50,000 counts/IP C1 saturates severely).
  - Because `m/z 18` (`H2O`) is by far the highest-count channel, omitting dead-time correction and `C2COUNTS` crossover selectively suppresses $x_{\text{H}_2\text{O}}$ and **artificially inflates all trace mixing ratios $x_j / x_{\text{H}_2\text{O}}$**. Our `pds_io.py` enforces exact dead-time correction, per-flyby empirical C1/C2 gain calibration, and saturation censoring.

---

## Assumption 5: Pure Poisson Likelihood vs Calibration-Error Overdispersion

- **Implicit assumption:** Raw count variance is purely Poisson ($\text{Var}(N_m) = \mu_m$), with zero systematic error in the 70 eV cracking matrix.
- **Verdict:** **COUNTEREXAMPLED (Spurious High-Count False Positives without Dispersion Floor).**
- **Numerical Proof:**
  At high water counts ($N_{18} \sim 2.5\times 10^5$), a realistic $+2.0\%$ calibration mismatch on `H2O`'s `m/z 17` fragment produces a nonzero `NH3` artifact ($Z = 0.84$, $\text{NH}_3/\text{H}_2\text{O} = 1.68\times 10^{-4}$ even when constrained by `m/z 16`, and $Z > 15$ when m/z 16+17 drift together). Incorporating the Quasi-Poisson fractional calibration floor $\epsilon_{\text{sys}} = 0.03$ drives this false `NH3` signal to **$Z = 0.00$, $\text{NH}_3/\text{H}_2\text{O} = 0.00$**, while preserving exact Poisson statistics ($\phi_m \approx 1$) in low-count trace channels ($N_m \lesssim 100$).

---

## Assumption 6: Sensitivity Scaling for NIST-Only Species Absent from `2004001_CAL_05.CSV`

- **Implicit assumption:** Scaling NIST 70 eV spectra (`H2S`, `PH3`, `CH3OH`, `CH2O`, `C3H6`, `C4H10`, `O2`) by relative total 70 eV electron-impact ionization cross-sections $\sigma_j / \sigma_{\text{H}_2\text{O}}$ introduces no bias in detection significance.
- **Verdict:** **PROVED MATHEMATICALLY & VERIFIED NUMERICALLY (Invariance of $Z_j$; Linear Scaling of $x_j$).**
- **Proof:**
  If column $j$ of the fragmentation matrix is scaled by a positive constant $a_j \mapsto c \cdot a_j$ ($c > 0$), then the reparameterization $x_j' = x_j / c$ preserves $A x$ identically for all $x_j \ge 0$, so both the full-model maximum likelihood $\ell_{\text{full}}$ and the $x_j = 0$ restricted maximum likelihood $\ell_{-j}$ are **strictly invariant**. Therefore:
  - Detection significance $Z_j = \sqrt{2(\ell_{\text{full}} - \ell_{-j})}$ is **exact and invariant** to sensitivity calibration errors (verified numerically: `Z_H2S_orig = 10.4193` vs `Z_H2S_scaled_1.3x = 10.4193`).
  - Mixing ratios and upper limits scale inversely with sensitivity (`x_orig / x_scaled = 1.3000`), so absolute abundances of NIST-only species carry an explicit $\pm 30\%$ systematic sensitivity uncertainty.

---

## Assumption 7: Velocity-Dependent Hypervelocity Impact Fragmentation ($v > 10\text{ km/s}$)

- **Implicit assumption:** A static 70 eV cracking matrix applies equally to slow flybys (E7/E14/E17/E18 at 7.4–7.7 km/s) and fast flybys (E3 at 14.4 km/s, E5 at 17.7 km/s).
- **Verdict:** **COUNTEREXAMPLED (High-Speed Cracking Bias).**
- **Physical & Numerical Evidence:** At $v = 14.4\text{–}17.7\text{ km/s}$, kinetic impact energy of a 44 Da molecule (`CO2`/`C3H8`) is $E_{\text{kin}} = \frac{1}{2} m v^2 \approx 47\text{–}72\text{ eV}$ — comparable to the 70 eV electron-impact ionization energy! Wall collisions shatter parent organics into lighter C1/C2 fragments and dissociate $\text{CO}_2 \to \text{CO} + \text{O}$. Therefore, our pre-registered protocol (`FREEZE.md` Section 5) requires **confirmed detections to be anchored in slow flybys ($v \le 8.5\text{ km/s}$)** and uses fast flybys (E3, E5) primarily to constrain the velocity-dependent wall-reaction slope!

---

## Assumption 8: Plume-to-Ocean Partitioning & Carbonate Speciation in Methanogenesis $\Delta G_r$

- **Implicit assumption:** Plume `CO2/H2O` can be plugged directly into $\Delta G_r = \Delta G^\circ_r + RT\ln Q$ as $a_{\text{CO}_2(\text{aq})}$.
- **Verdict:** **COUNTEREXAMPLED (Up to 26 kJ/mol Bias if Alkaline Speciation Is Ignored).**
- **Numerical Proof:**
  In Enceladus's alkaline ocean ($\text{pH} = 9\text{–}11$), dissolved inorganic carbon is overwhelmingly $\text{HCO}_3^-$ and $\text{CO}_3^{2-}$, not neutral $\text{CO}_2(\text{aq})$:
  - At $T = 273.15\text{ K}$, $\alpha_0(\text{pH } 9.0) = 3.41\times 10^{-3}$ vs $\alpha_0(\text{pH } 11.0) = 1.04\times 10^{-5}$ (a $327\times$ drop!).
  - For nominal plume ratios ($\text{H}_2 = 0.5\%, \text{CO}_2 = 0.5\%, \text{CH}_4 = 0.2\%$), $\Delta G_r = -175.75\text{ kJ/mol}$ at pH 9.0 vs $-162.59\text{ kJ/mol}$ at pH 11.0, whereas ignoring speciation yields $-188.65\text{ kJ/mol}$ (an artificial bias of up to **$26.1\text{ kJ/mol}$**). Our `thermodynamics.py` explicitly models $\alpha_0(\text{pH}, T)$ across $T \in [273, 373]\text{ K}$ and $\text{pH} \in [9, 11]$.

---

## Assumption 9: Unblended Identifiability of Ethane (`C2H6`) in the Presence of `CH2O + C2H4`

- **Implicit assumption:** `C2H6` (molecular ion m/z 30, base peak m/z 28) is uniquely identifiable independently of `CH2O` and `C2H4`.
- **Verdict:** **COUNTEREXAMPLED (Partial Mixture Degeneracy Discovered in Swarm-the-Nulls).**
- **Numerical Evidence:**
  - `C2H6` has cracking peaks `m/z 28 (1.00), 30 (0.34), 27 (0.28), 29 (0.25), 26 (0.17)`.
  - A linear combination of `CH2O` (`29: 1.00, 30: 0.78, 28: 0.35`) + `C2H4` (`28: 1.00, 27: 0.52, 26: 0.46`) reconstructs all 5 major peaks of `C2H6` closely, leaving only the `30/29` ratio (`1.38` vs `0.78`) to separate them.
  - In our 2,000-trial synthetic injection swarm, exact profile likelihood (Solver C) recovered `C2H6` with **81.7% detection rate at $Z \ge 4$** and **10.5% median abundance error** (whereas L1-LASSO Solver B reported 99.3% only because L1 sparsity arbitrarily zeroed `CH2O + C2H4`, masking the true mixture degeneracy!).

