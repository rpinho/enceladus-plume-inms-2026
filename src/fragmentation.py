"""Fragmentation matrix & sensitivity loader from official NASA PDS INMS CAL + NIST JCAMP-DX."""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

# 23-species pre-registered basis (FREEZE.md Section 2)
SPECIES_BASIS: List[str] = [
    "H2O",
    "H2",
    "CH4",
    "CO2",
    "NH3",
    "CO",
    "N2",
    "HCN",
    "C2H2",
    "C2H4",
    "C2H6",
    "C3H6",
    "C3H8",
    "CH3CCH",
    "C4H6",
    "C4H10",
    "C6H6",
    "H2S",
    "PH3",
    "CH3OH",
    "CH2O",
    "O2",
    "AR",
]

# Relative 70 eV electron-impact ionization cross-section scaling (sigma_j / sigma_H2O)
# for species absent from PDS 2004001_CAL_05.CSV, using standard NIST/Kim-Rudd/Fitch-Sauter
# 70 eV total ionization cross sections relative to H2O (2.28 A^2):
#   H2S: 4.10 A^2 -> 1.80x H2O
#   PH3: 4.50 A^2 -> 1.97x H2O
#   CH3OH: 4.65 A^2 -> 2.04x H2O
#   CH2O: 3.15 A^2 -> 1.38x H2O
#   C3H6: 7.70 A^2 -> 3.38x H2O (scaled to major-peak sensitivity ~0.00080)
#   C4H10: 11.4 A^2 -> 5.00x H2O (distributed across more fragments -> major-peak sens ~0.00085)
#   O2: 2.44 A^2 -> 1.07x H2O
# We compute major-peak sensitivity as: Sens_j = Sens_H2O * (sigma_j / sigma_H2O) * (sum_H2O / sum_j)
# so that TOTAL ion yield across all fragments scales strictly with total ionization cross section!
NIST_REL_IONIZATION_XSEC: Dict[str, float] = {
    "H2S": 1.80,
    "PH3": 1.97,
    "CH3OH": 2.04,
    "CH2O": 1.38,
    "C3H6": 3.38,
    "C4H10": 5.00,
    "O2": 1.07,
}


@dataclass(frozen=True)
class FragmentationLibrary:
    species: List[str]
    masses: np.ndarray  # integer m/z 1..99, shape (99,)
    # A_counts[m_idx, j] = counts/IP per unit density of species j at m/z = masses[m_idx]
    # Normalized so that x_j is proportional to number density (cm^-3), and x_j / x_H2O is exact molar mixing ratio!
    A_density: np.ndarray  # shape (99, n_species)
    # A_norm[m_idx, j] = cracking pattern normalized to major peak = 1.0
    A_cracking: np.ndarray  # shape (99, n_species)
    sensitivities: np.ndarray  # major-peak sensitivity per species, shape (n_species,)
    sources: Dict[str, str]


def parse_pds_cal_csv(cal_path: Path) -> Dict[str, Tuple[float, Dict[int, float]]]:
    """Parse NASA PDS 2004001_CAL_05.CSV for Closed-Source 70 eV FM entries."""
    out: Dict[str, Tuple[float, Dict[int, float]]] = {}
    with open(cal_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row["Source"].strip() != "CS" or row["El_En"].strip() != "70" or row["Unit"].strip() != "FM":
                continue
            formula = row["Formula"].strip()
            sens = float(row["Sens"])
            num_pks = int(row["NumPks"])
            peaks: Dict[int, float] = {}
            for k in range(1, num_pks + 1):
                mk = row.get(f"Mass_{k:02d}", "").strip()
                fk = row.get(f"Frac_{k:02d}", "").strip()
                if not mk or not fk:
                    continue
                mz = int(round(float(mk)))
                frac = float(fk)
                if 1 <= mz <= 99 and frac > 0.0:
                    peaks[mz] = peaks.get(mz, 0.0) + frac
            out[formula] = (sens, peaks)
    return out


def parse_nist_jdx(jdx_path: Path) -> Dict[int, float]:
    """Parse NIST Chemistry WebBook JCAMP-DX 4.24 mass spectrum peak table."""
    text = jdx_path.read_text(encoding="utf-8")
    in_table = False
    raw_peaks: Dict[int, float] = {}
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("##PEAK TABLE=") or s.startswith("##XYDATA="):
            in_table = True
            continue
        if s.startswith("##END="):
            break
        if in_table:
            for token in re.findall(r"(\d+(?:\.\d+)?)\s*,\s*(\d+(?:\.\d+)?)", s):
                mz = int(round(float(token[0])))
                val = float(token[1])
                if 1 <= mz <= 99 and val > 0.0:
                    raw_peaks[mz] = raw_peaks.get(mz, 0.0) + val
    if not raw_peaks:
        raise ValueError(f"No peaks parsed from {jdx_path}")
    max_val = max(raw_peaks.values())
    return {mz: val / max_val for mz, val in raw_peaks.items()}


def load_fragmentation_library(repo_root: Path | None = None) -> FragmentationLibrary:
    """Load the pre-registered 23-species fragmentation library."""
    if repo_root is None:
        repo_root = Path(__file__).resolve().parent.parent
    cal_path = repo_root / "data" / "calib" / "2004001_CAL_05.CSV"
    nist_dir = repo_root / "data" / "nist"

    pds_data = parse_pds_cal_csv(cal_path)
    sens_h2o, peaks_h2o = pds_data["H2O"]
    sum_h2o = sum(peaks_h2o.values())

    masses = np.arange(1, 100, dtype=int)
    n_sp = len(SPECIES_BASIS)
    A_cracking = np.zeros((99, n_sp), dtype=float)
    sensitivities = np.zeros(n_sp, dtype=float)
    sources: Dict[str, str] = {}

    for j, sp in enumerate(SPECIES_BASIS):
        if sp in pds_data:
            sens, peaks = pds_data[sp]
            sources[sp] = "PDS_CAL_05"
        else:
            jdx_path = nist_dir / f"{sp}.jdx"
            if not jdx_path.exists():
                raise FileNotFoundError(f"Missing NIST spectrum for {sp}: {jdx_path}")
            peaks = parse_nist_jdx(jdx_path)
            sum_j = sum(peaks.values())
            rel_xsec = NIST_REL_IONIZATION_XSEC[sp]
            sens = sens_h2o * rel_xsec * (sum_h2o / sum_j)
            sources[sp] = "NIST_JDX"

        # Normalize cracking pattern so major peak == 1.0
        max_p = max(peaks.values())
        for mz, frac in peaks.items():
            A_cracking[mz - 1, j] = frac / max_p
        sensitivities[j] = sens

    # Scale A_density by (sens_j / sens_h2o) so x_H2O is in H2O-equivalent counts/IP
    # and x_j / x_H2O is the EXACT molar mixing ratio!
    rel_sens = sensitivities / sens_h2o
    A_density = A_cracking * rel_sens[None, :]

    return FragmentationLibrary(
        species=list(SPECIES_BASIS),
        masses=masses,
        A_density=A_density,
        A_cracking=A_cracking,
        sensitivities=sensitivities,
        sources=sources,
    )


def build_velocity_adjusted_matrix(
    lib: FragmentationLibrary,
    v_kms: float,
    source_mode: str = "CSN",
    impact_crack_rate: float = 0.04,
) -> np.ndarray:
    """
    Build velocity-adjusted fragmentation matrix A(v) for Solver C.

    At high flyby speeds (v > 10 km/s, e.g. E3 at 14.4 km/s and E5 at 17.7 km/s),
    hypervelocity impacts on the Cassini INMS Ti antechamber walls (CSN mode)
    induce partial dissociation of heavy organic molecules (M >= 26) into C1/C2
    fragments (m/z 12, 13, 14, 15, 26, 27, 28) and slight CO2 -> CO (m/z 28)
    cracking. In OSNB mode (open-source beaming), molecules bypass wall thermalization.
    """
    A = lib.A_density.copy()
    if source_mode.upper() == "OSNB" or v_kms <= 10.0:
        return A

    gamma = min(0.45, impact_crack_rate * (v_kms - 10.0))
    if gamma <= 0.0:
        return A

    # Heavy organics subject to hypervelocity wall cracking
    heavy_organics = {
        "C2H4", "C2H6", "C3H6", "C3H8", "CH3CCH", "C4H6", "C4H10", "C6H6", "CH3OH", "CH2O",
    }
    frag_targets = [11, 12, 13, 14, 25, 26, 27]  # m/z 12,13,14,15,26,27,28 (0-indexed)
    frag_weights = np.array([0.08, 0.08, 0.12, 0.14, 0.16, 0.18, 0.24], dtype=float)
    frag_weights /= frag_weights.sum()

    for j, sp in enumerate(lib.species):
        if sp in heavy_organics:
            col = A[:, j].copy()
            # Transfer fraction gamma from m/z >= 29 to lighter C1/C2 fragments
            high_mask = lib.masses >= 29
            transferred = gamma * col[high_mask].sum()
            col[high_mask] *= (1.0 - gamma)
            col[frag_targets] += transferred * frag_weights
            A[:, j] = col
        elif sp == "CO2":
            # Mild hypervelocity CO2 -> CO + O enhancement at m/z 28 and 16
            col = A[:, j].copy()
            shift = 0.25 * gamma * col[43]  # from m/z 44
            col[43] -= shift
            col[27] += 0.75 * shift  # m/z 28 (CO)
            col[15] += 0.25 * shift  # m/z 16 (O)
            A[:, j] = col

    return A
