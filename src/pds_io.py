"""NASA PDS Cassini INMS Level 1A (CO-S-INMS-3-L1A-U-V1.0) downloader and spectrum extractor."""
from __future__ import annotations

import csv
import hashlib
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import requests

PDS_BASE_URL = "https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN"

# Pre-registered Enceladus flyby manifest (FREEZE.md Section 1)
FLYBY_MANIFEST: Dict[str, Dict] = {
    "E2": {
        "date": "2005-07-14",
        "v_kms_nom": 8.2,
        "alt_km_nom": 168.0,
        "files": [
            "2005/182_212_JUL/195/200519519_L1A_05.CSV",
            "2005/182_212_JUL/195/200519520_L1A_05.CSV",
        ],
    },
    "E3": {
        "date": "2008-03-12",
        "v_kms_nom": 14.4,
        "alt_km_nom": 50.0,
        "files": [
            "2008/061_091_MAR/072/200807218_L1A_05.CSV",
            "2008/061_091_MAR/072/200807219_L1A_05.CSV",
        ],
    },
    "E5": {
        "date": "2008-10-09",
        "v_kms_nom": 17.7,
        "alt_km_nom": 25.0,
        "files": [
            "2008/275_305_OCT/283/200828318_L1A_05.CSV",
            "2008/275_305_OCT/283/200828319_L1A_05.CSV",
        ],
    },
    "E7": {
        "date": "2009-11-02",
        "v_kms_nom": 7.7,
        "alt_km_nom": 99.0,
        "files": [
            "2009/305_334_NOV/306/200930607_L1A_05.CSV",
            "2009/305_334_NOV/306/200930608_L1A_05.CSV",
        ],
    },
    "E14": {
        "date": "2011-10-01",
        "v_kms_nom": 7.4,
        "alt_km_nom": 99.0,
        "files": [
            "2011/274_304_OCT/274/201127413_L1A_05.CSV",
            "2011/274_304_OCT/274/201127414_L1A_05.CSV",
        ],
    },
    "E17": {
        "date": "2012-03-27",
        "v_kms_nom": 7.5,
        "alt_km_nom": 74.0,
        "files": [
            "2012/061_091_MAR/087/201208718_L1A_05.CSV",
            "2012/061_091_MAR/087/201208719_L1A_05.CSV",
        ],
    },
    "E18": {
        "date": "2012-04-14",
        "v_kms_nom": 7.5,
        "alt_km_nom": 74.0,
        "files": [
            "2012/092_121_APR/105/201210513_L1A_05.CSV",
            "2012/092_121_APR/105/201210514_L1A_05.CSV",
        ],
    },
    "E21": {
        "date": "2015-10-28",
        "v_kms_nom": 8.5,
        "alt_km_nom": 49.0,
        "files": [
            "2015/274_304_OCT/301/201530115_L1A_06.CSV",
            "2015/274_304_OCT/301/201530116_L1A_06.CSV",
        ],
    },
}

# INMS detector constants (Waite et al. 2004 / empirical PDS L1A C1/C2 calibration)
T_IP_SEC = 0.031  # 31 ms per integration period
DEAD_TIME_SEC = 60.0e-9  # 60 ns non-paralyzable dead time
C1_CROSSOVER_COUNTS = 15000.0
C1_SATURATION_COUNTS = 50000.0
NOMINAL_C1_C2_GAIN = 4500.0


@dataclass
class FlybySpectrum:
    flyby: str
    source_mode: str
    v_kms: float
    min_alt_km: float
    c1_c2_gain: float
    n_c2_crossover_rows: int
    n_censored_rows: int
    # Arrays of length 99 (index m-1 corresponds to m/z = m)
    plume_counts: np.ndarray  # effective total counts summed over plume window
    plume_n_ip: np.ndarray    # total integration periods per m/z in plume window
    bg_counts: np.ndarray     # effective total counts summed over background window
    bg_n_ip: np.ndarray       # total integration periods per m/z in background window
    valid_mask: np.ndarray    # bool mask of channels with plume_n_ip > 0 and not censored

    @property
    def plume_rate(self) -> np.ndarray:
        return np.where(self.plume_n_ip > 0, self.plume_counts / np.maximum(self.plume_n_ip, 1.0), 0.0)

    @property
    def bg_rate(self) -> np.ndarray:
        return np.where(self.bg_n_ip > 0, self.bg_counts / np.maximum(self.bg_n_ip, 1.0), 0.0)


def apply_dead_time_correction(
    c1: float,
    c2: float,
    coadd: float,
    c1_c2_gain: float = NOMINAL_C1_C2_GAIN,
) -> Tuple[Optional[float], bool, bool]:
    """
    Convert raw (C1COUNTS, C2COUNTS) for a row with `coadd` co-added IPs into
    dead-time-corrected effective counts.

    Returns: (effective_counts_or_None_if_censored, used_c2, is_censored)
    """
    coadd_eff = max(1.0, float(coadd))
    c1_per_ip = c1 / coadd_eff
    c2_per_ip = c2 / coadd_eff

    if c1_per_ip >= C1_CROSSOVER_COUNTS:
        if c2_per_ip > 0.0:
            # Use low-gain counter C2 scaled by calibrated C1/C2 gain
            return c2 * c1_c2_gain, True, False
        if c1_per_ip >= C1_SATURATION_COUNTS:
            # Saturated C1 without C2 backup -> censor
            return None, False, True

    # Non-paralyzable dead-time correction on C1
    denom = 1.0 - (c1_per_ip * DEAD_TIME_SEC / T_IP_SEC)
    if denom <= 0.1:
        # Extreme dead-time saturation without C2 -> censor
        return None, False, True
    return c1 / denom, False, False


def download_pds_file(rel_path: str, raw_dir: Path, timeout: int = 120, max_retries: int = 3) -> Path:
    """Download a PDS L1A CSV file with streaming and retries if not already cached locally."""
    local_path = raw_dir / Path(rel_path).name
    if local_path.exists() and local_path.stat().st_size > 1000:
        return local_path
    local_path.parent.mkdir(parents=True, exist_ok=True)
    url = f"{PDS_BASE_URL}/{rel_path}"
    last_err = None
    for attempt in range(max_retries):
        try:
            tmp_path = local_path.with_suffix(".CSV.tmp")
            with requests.get(url, stream=True, timeout=timeout) as resp:
                resp.raise_for_status()
                with open(tmp_path, "wb") as f:
                    for chunk in resp.iter_content(chunk_size=1024 * 256):
                        if chunk:
                            f.write(chunk)
            tmp_path.replace(local_path)
            return local_path
        except Exception as exc:
            last_err = exc
    raise RuntimeError(f"Failed to download {url} after {max_retries} attempts: {last_err}") from last_err


def _safe_float(val: str) -> Optional[float]:
    s = val.strip()
    if not s or s.upper() in ("NULL", "NAN", "N/A"):
        return None
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except ValueError:
        return None


def extract_flyby_spectra(
    flyby: str,
    csv_paths: List[Path],
    plume_window_s: float = 60.0,
    bg_inner_s: float = 300.0,
    bg_outer_s: float = 900.0,
    v_kms_fallback: float = 8.0,
) -> Dict[str, FlybySpectrum]:
    """
    Parse one or more hourly L1A CSV files for a flyby and return a dict mapping
    source_mode ('CSN', 'OSNB') -> FlybySpectrum.
    """
    # Pass 1: collect rows per source_mode (only CSN and OSNB) and calibrate C1/C2 gain
    rows_by_mode: Dict[str, List[Tuple[float, int, float, float, float, Optional[float], Optional[float]]]] = {}
    # Store (c1_deadtime_corrected_ip, c2_ip) pairs in overlap window for unbiased ratio-of-sums gain
    gain_pairs_by_mode: Dict[str, List[Tuple[float, float]]] = {}

    for csv_path in csv_paths:
        with open(csv_path, "r", encoding="utf-8", errors="replace") as f:
            header_line = f.readline()
            col_names = [c.strip().strip('"').upper() for c in header_line.split(",")]
            units_line = f.readline()
            units = [u.strip().strip('"').lower() for u in units_line.split(",")]
            # Skip LINE3 (axis labels) per PDS3 L1A_STRUCT
            _ = f.readline()

            idx = {name: i for i, name in enumerate(col_names)}
            mass_col = "MASS" if "MASS" in idx else ("MASS_PER_CHARGE" if "MASS_PER_CHARGE" in idx else None)
            if mass_col is None:
                raise KeyError(f"Missing MASS / MASS_PER_CHARGE column in {csv_path}")
            req_cols = ["TIME_CA", "SOURCE", "C1COUNTS", "C2COUNTS"]
            for rc in req_cols:
                if rc not in idx:
                    raise KeyError(f"Missing required L1A column {rc} in {csv_path}")

            i_tca = idx["TIME_CA"]
            tca_unit = units[i_tca] if i_tca < len(units) else "s"
            tca_scale = 1e-3 if tca_unit == "ms" else 1.0
            i_src = idx["SOURCE"]
            i_targ = idx.get("TARGET")
            i_mass = idx[mass_col]
            i_c1 = idx["C1COUNTS"]
            i_c2 = idx["C2COUNTS"]
            i_coadd = idx.get("COADD_CNT")
            i_rel = idx.get("DATA_RELIABILITY")
            i_alt = idx.get("ALT_T")
            i_vx = idx.get("SC_VEL_T_X")
            i_vy = idx.get("SC_VEL_T_Y")
            i_vz = idx.get("SC_VEL_T_Z")

            reader = csv.reader(f)
            for parts in reader:
                if len(parts) <= max(i_tca, i_src, i_mass, i_c1, i_c2):
                    continue
                src = parts[i_src].strip().strip('"').upper()
                if src not in ("CSN", "OSNB"):
                    continue
                if i_targ is not None and i_targ < len(parts):
                    targ_val = parts[i_targ].strip().strip('"').upper()
                    if targ_val and "ENCELADUS" not in targ_val:
                        continue
                # Check reliability flag if present (0 or empty is valid; nonzero bad packet)
                if i_rel is not None and i_rel < len(parts):
                    rel_val = _safe_float(parts[i_rel])
                    if rel_val is not None and int(round(rel_val)) != 0:
                        continue
                tca_raw = _safe_float(parts[i_tca])
                mass_f = _safe_float(parts[i_mass])
                c1 = _safe_float(parts[i_c1])
                c2 = _safe_float(parts[i_c2])
                if tca_raw is None or mass_f is None or c1 is None or c2 is None:
                    continue
                tca = tca_raw * tca_scale
                if abs(tca) > bg_outer_s:
                    continue
                mz = int(round(mass_f))
                if not (1 <= mz <= 99):
                    continue
                coadd = _safe_float(parts[i_coadd]) if (i_coadd is not None and i_coadd < len(parts)) else 1.0
                coadd = max(1.0, coadd if coadd is not None else 1.0)
                alt = _safe_float(parts[i_alt]) if (i_alt is not None and i_alt < len(parts)) else None
                vel = None
                if i_vx is not None and i_vy is not None and i_vz is not None and max(i_vx, i_vy, i_vz) < len(parts):
                    vx = _safe_float(parts[i_vx])
                    vy = _safe_float(parts[i_vy])
                    vz = _safe_float(parts[i_vz])
                    if vx is not None and vy is not None and vz is not None:
                        v_mag = math.sqrt(vx * vx + vy * vy + vz * vz)
                        if 1.0 <= v_mag <= 30.0:
                            vel = v_mag

                rows_by_mode.setdefault(src, []).append((tca, mz, c1, c2, coadd, alt, vel))

                # Overlap region for empirical C1/C2 gain calibration:
                # At true Cassini INMS gain ~3,800-5,500, 5,000 <= C1_ip <= 35,000 yields C2_ip >= 1.
                # Apply non-paralyzable dead-time correction to C1_ip before ratio-of-sums calibration.
                c1_ip = c1 / coadd
                c2_ip = c2 / coadd
                if 5000.0 <= c1_ip <= 35000.0 and c2_ip >= 1.0:
                    dt_denom = 1.0 - (c1_ip * DEAD_TIME_SEC / T_IP_SEC)
                    if dt_denom > 0.1:
                        gain_pairs_by_mode.setdefault(src, []).append((c1_ip / dt_denom, c2_ip))

    spectra: Dict[str, FlybySpectrum] = {}
    for src, rlist in rows_by_mode.items():
        pairs = gain_pairs_by_mode.get(src, [])
        sum_c2 = sum(p[1] for p in pairs)
        if len(pairs) >= 3 and sum_c2 >= 5.0:
            c1_c2_gain = float(sum(p[0] for p in pairs) / sum_c2)
        else:
            c1_c2_gain = NOMINAL_C1_C2_GAIN

        plume_counts = np.zeros(99, dtype=float)
        plume_n_ip = np.zeros(99, dtype=float)
        bg_counts = np.zeros(99, dtype=float)
        bg_n_ip = np.zeros(99, dtype=float)
        censored_channels = np.zeros(99, dtype=bool)

        n_c2_rows = 0
        n_cens_rows = 0
        alts: List[float] = []
        vels: List[float] = []

        for tca, mz, c1, c2, coadd, alt, vel in rlist:
            in_plume = abs(tca) <= plume_window_s
            in_bg = bg_inner_s <= abs(tca) <= bg_outer_s
            if not (in_plume or in_bg):
                continue

            eff_cnt, used_c2, is_cens = apply_dead_time_correction(c1, c2, coadd, c1_c2_gain)
            if used_c2:
                n_c2_rows += 1
            if is_cens or eff_cnt is None:
                n_cens_rows += 1
                if in_plume:
                    censored_channels[mz - 1] = True
                continue

            if in_plume:
                plume_counts[mz - 1] += eff_cnt
                plume_n_ip[mz - 1] += coadd
                if alt is not None:
                    alts.append(alt)
                if vel is not None:
                    vels.append(vel)
            elif in_bg:
                bg_counts[mz - 1] += eff_cnt
                bg_n_ip[mz - 1] += coadd

        valid_mask = (plume_n_ip > 0) & (~censored_channels)
        if valid_mask.sum() < 2:
            continue

        spectra[src] = FlybySpectrum(
            flyby=flyby,
            source_mode=src,
            v_kms=float(np.median(vels)) if vels else v_kms_fallback,
            min_alt_km=float(np.min(alts)) if alts else float("nan"),
            c1_c2_gain=c1_c2_gain,
            n_c2_crossover_rows=n_c2_rows,
            n_censored_rows=n_cens_rows,
            plume_counts=plume_counts,
            plume_n_ip=plume_n_ip,
            bg_counts=bg_counts,
            bg_n_ip=bg_n_ip,
            valid_mask=valid_mask,
        )

    return spectra
