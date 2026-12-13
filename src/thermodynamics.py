"""Chemical disequilibrium (methanogenesis Gibbs free energy) calculator for Enceladus ocean."""
from __future__ import annotations

from typing import Dict, Tuple

import numpy as np

R_KJ = 8.314462618e-3  # kJ / (mol * K)


def standard_dg0_methanogenesis_aq(T_K: float) -> float:
    """
    Standard Gibbs free energy of aqueous methanogenesis (kJ / mol CH4):
        CO2(aq) + 4 H2(aq) -> CH4(aq) + 2 H2O(l)
    Using NIST / SUPCRT92 standard AQUEOUS thermodynamic data at 298.15 K:
        Delta G^0_r(298.15 K) = -193.2 kJ/mol
        Delta H^0_r(298.15 K) = -230.2 kJ/mol  (aqueous, NOT gas-phase -253.0 kJ/mol)
    Gibbs-Helmholtz approximation over 273–373 K:
        Delta G^0_r(T) = Delta H^0_r + (T / 298.15) * (Delta G^0_r(298.15) - Delta H^0_r)
    """
    dg_298 = -193.2  # kJ/mol
    dh_298 = -230.2  # kJ/mol (aqueous)
    return dh_298 + (T_K / 298.15) * (dg_298 - dh_298)


def co2_fraction_of_dic(pH: float, T_K: float) -> float:
    """
    Fraction of dissolved inorganic carbon (DIC) present as neutral CO2(aq)
    at given pH and temperature T_K:
        alpha_0 = 1 / (1 + K1/[H+] + K1*K2/[H+]^2)
    Using standard Millero / Plummer-Busenberg pK1(T), pK2(T) approximations.
    """
    # At 273 K: pK1 ~ 6.58, pK2 ~ 10.63; at 298 K: pK1 ~ 6.35, pK2 ~ 10.33; at 373 K: pK1 ~ 6.45, pK2 ~ 10.14
    dT = (T_K - 298.15) / 100.0
    pK1 = 6.35 - 0.55 * dT + 0.90 * (dT ** 2)
    pK2 = 10.33 - 0.95 * dT + 0.95 * (dT ** 2)
    log_r1 = pH - pK1
    log_r2 = 2.0 * pH - (pK1 + pK2)
    denom = 1.0 + 10.0 ** log_r1 + 10.0 ** log_r2
    return 1.0 / denom


def compute_methanogenesis_dg(
    f_h2: float,
    f_co2: float,
    f_ch4: float,
    T_K: float = 273.15,
    pH: float = 9.5,
    volatile_partition: float = 1.0,
) -> float:
    """
    Compute Gibbs free energy Delta G_r (kJ / mol CH4) for aqueous methanogenesis
    from plume molar mixing ratios relative to H2O (f_i = n_i / n_H2O).

    Convert plume molar ratio relative to H2O into aqueous molality (mol / kg H2O):
        m_i = volatile_partition * f_i * 55.508 mol/kg
    where `volatile_partition = 1.0` assumes complete vaporization (upper bound on
    dissolved volatile molality), while `volatile_partition ~ 0.01-0.10` accounts for
    Henry's-law exsolution enrichment of sparingly soluble volatiles (H2, CH4) in the
    plume gas relative to the subsurface ocean (yielding ocean m_H2 ~ 1-15 mmol/kg).
    For CO2, neutral CO2(aq) activity accounts for alkaline carbonate speciation:
        a_CO2(aq) = alpha_0(pH, T) * m_DIC.
    """
    vp = max(float(volatile_partition), 1e-6)
    m_h2 = max(f_h2, 1e-12) * 55.508 * vp
    m_ch4 = max(f_ch4, 1e-12) * 55.508 * vp
    m_dic = max(f_co2, 1e-12) * 55.508
    a_co2 = max(m_dic * co2_fraction_of_dic(pH, T_K), 1e-18)

    dg0 = standard_dg0_methanogenesis_aq(T_K)
    ln_q = np.log(m_ch4) - np.log(a_co2) - 4.0 * np.log(m_h2)
    return float(dg0 + R_KJ * T_K * ln_q)


def methanogenesis_mc_summary(
    f_h2_mean: float,
    f_h2_se: float,
    f_co2_mean: float,
    f_co2_se: float,
    f_ch4_mean: float,
    f_ch4_se: float,
    n_mc: int = 5000,
    seed: int = 12345,
    volatile_partition: float = 1.0,
) -> Dict[str, Dict[str, float]]:
    """Evaluate Delta G_r across Enceladus ocean (T, pH) grid with MC uncertainty propagation."""
    rng = np.random.default_rng(seed)
    h2_s = np.maximum(rng.normal(f_h2_mean, max(f_h2_se, 1e-6), size=n_mc), 1e-6)
    co2_s = np.maximum(rng.normal(f_co2_mean, max(f_co2_se, 1e-6), size=n_mc), 1e-6)
    ch4_s = np.maximum(rng.normal(f_ch4_mean, max(f_ch4_se, 1e-6), size=n_mc), 1e-6)

    grid: Dict[str, Dict[str, float]] = {}
    for T_K in (273.15, 323.15, 373.15):
        for pH in (9.0, 10.0, 11.0):
            dg_vals = np.array([
                compute_methanogenesis_dg(
                    h2_s[i], co2_s[i], ch4_s[i], T_K=T_K, pH=pH, volatile_partition=volatile_partition
                )
                for i in range(n_mc)
            ])
            key = f"T{int(round(T_K))}K_pH{pH:.1f}"
            grid[key] = {
                "T_K": T_K,
                "pH": pH,
                "dg_median_kj_mol": float(np.median(dg_vals)),
                "dg_p05_kj_mol": float(np.percentile(dg_vals, 5)),
                "dg_p95_kj_mol": float(np.percentile(dg_vals, 95)),
                "prob_exergonic_lt_m20": float(np.mean(dg_vals < -20.0)),
            }
    return grid
