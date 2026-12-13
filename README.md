# Pre-Registered Blind Reanalysis of Cassini INMS Enceladus Plume Spectra (E2–E21)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25159210.svg)](https://doi.org/10.5281/zenodo.25159210)

> **AI-Assistance & Review Disclosure:** Directed by Ricardo Pinho; analysis and independent blind `CLEAN_ROOM` refereeing performed by AI agents; numbers reproduced from a fresh clone. **Not externally peer-reviewed.**

A strictly blinded, pre-registered reanalysis of public NASA PDS Cassini Ion and Neutral Mass Spectrometer (INMS) Level 1A mass spectra (`CO-S-INMS-3-L1A-U-V1.0`) across eight Enceladus flybys (`E2`, `E3`, `E5`, `E7`, `E14`, `E17`, `E18`, `E21`; `7.4–17.7 km/s`; 9 flyby/mode spectra).

## Key Results (R2 Accepted)

All pre-unblinding control gates (`4,200` synthetic injection, null, scrambled-channel, and Ti-wall ensemble trials) passed on HEAD (`ALL_GATES_PASSED = True`), and an independent blind `CLEAN_ROOM` referee verified all R1 fixes and returned **`VERDICT: ACCEPT`** (`REFEREE_R2.md`).

| Quantity | Value (Solver C, R2 Final) | Notes / Caveats |
|---|---|---|
| **Ti-wall `H2` artifact (`CSN` vs velocity)** | `0.00%` (E14) → `2.90%` (E21) → `21.45%` (E3) → `51.25%` (E5) | Nonlinear velocity rise (`slope_z = 53.8σ`); proves severe CSN wall `H2O → H2` contamination |
| **Wall-free native `H2/H2O` (`E21_OSNB`)** | **`0.315%`** (`95% CI: [0.150%, 0.506%]`, `Z = 3.48`) | `9.2×` lower than `E21_CSN` (`2.90%`) in the same 120 s CA window; conservative lower bound (see `GRIEF.md`) |
| **`CO2 / H2O` (slow CSN)** | `0.44%–0.85%` (median `0.585%`, `Z = 62.6–82.6`) | Confirmed across E7/E14/E17/E18/E21 |
| **`CH4 / H2O` (slow CSN)** | `0.105%–0.190%` (median `0.121%`, `Z = 29.3–36.6`) | Confirmed across E7/E14/E17/E18/E21 |
| **Combined `CO + N2` (`m/z 28`, slow CSN)** | `0.33%–2.01%` (`Z = 7.2–25.5`) | `CO` vs `N2` 99.97% collinear (`κ = 111.1`); only combined budget is robust |
| **`C2H2` / `C3H6` (slow CSN)** | `C2H2`: `0.026%–0.060%`; `C3H6`: `0.003%–0.020%` | Confirmed in E7–E18 (`C2H2`) / E7–E21 (`C3H6`) |
| **Blended `HCN + C2H3+` (`m/z 27`)** | `0.074%–0.318%` (`Z = 3.6–8.3`) | Blended upper-bound detection (cannot exclude `C2H3+`, see `GRIEF.md`) |
| **`NH3` (slow CSN)** | `0.00%–0.13%` (`Z ≤ 2.4`) | **Unconfirmed / tentative**; masked below ~0.3% by 3% `H2O` `m/z 17` calibration floor |
| **`H2S` / `PH3` (E18 95% UL)** | `H2S < 5 ppm` (`Z ≤ 0.4`), `PH3 < 6 ppm` (`Z ≤ 1.8`) | Clean non-detections across all flybys |
| **`CH3OH` (E7–E18 95% UL)** | `< 14–31 ppm` (`Z ≤ 2.9`) | Single-flyby tentative `48 ppm` (`Z = 4.6`) in E21 only; unconfirmed |
| **Methanogenesis `ΔG_r` (Henry's-law, `vp = 0.03`)** | **`-145.8` to `-93.5 kJ/mol`** (`273 K, pH 9` to `373 K, pH 11`) | `P(ΔG_r < -20 kJ/mol) = 0.9998` at `373 K, pH 11`; direct plume (`vp = 1.0`): `-169.7` to `-126.1 kJ/mol`. Indicates **metabolic habitability**, not proof of life. |

## Repository Layout

- `FREEZE.md` — Pre-registered blind analysis protocol, PDS manifest, solver definitions, and pass gates.
- `ASSUMPTIONS.md` — Explicit audit of modeling assumptions and sensitivity checks.
- `GRIEF.md` — Harsh self-critique, full disclosure of degeneracies/weaknesses, and log of all 11 regression-tested bugs.
- `REFEREE_R1.md`, `REFEREE_R2.md` — Independent blind `CLEAN_ROOM` referee reports (R1 revisions → R2 `VERDICT: ACCEPT`).
- `LAUNCH_FACTS.md`, `STATUS.md` — Verified quantitative summary and release checklist.
- `src/` — Self-contained Python pipeline (`pds_io.py`, `fragmentation.py`, `solvers.py`, `thermodynamics.py`, `swarm_controls.py`, `unblind_real.py`, `audit_assumptions.py`, `summarize_results.py`).
- `tests/test_pipeline.py` — `19` unit and regression tests (`pytest`).
- `data/calib/2004001_CAL_05.CSV` & `data/nist/*.jdx` — Official NASA PDS INMS calibration table and NIST Chemistry WebBook (SRD 69) 70 eV EI reference spectra.
- `results/` — Saved JSON and Markdown outputs from the HEAD 4,200-trial control swarm and 9-spectrum unblinding run (`controls_summary.json`, `real_flybys_results.json`, `real_flybys_report.md`, `assumption_audits.json`).

> **Raw NASA PDS Data (`data/pds_raw/`):** The 16 hourly Cassini INMS L1A CSV files (~773 MB total) are excluded from git/Zenodo for size. `src/unblind_real.py` automatically downloads them on demand from the official NASA PDS PPI archive (`https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/`) using the exact manifest in `src/pds_io.py` and `FREEZE.md`.

## Reproduction

Requires Python 3.11+ with `numpy`, `scipy`, `requests`, and `pytest`.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy requests pytest

# 1. Run all 19 unit & regression tests
pytest -v

# 2. (Optional) Re-run the 4,200-trial pre-unblinding control swarm (~2.5 min)
python -m src.swarm_controls

# 3. Download raw NASA PDS L1A CSVs (~773 MB) and reproduce all 9 real flyby spectra
python -m src.unblind_real
```

## Citation

```bibtex
@software{pinho_2026_25159210,
  author       = {Pinho, Ricardo},
  title        = {{Pre-Registered Blind Reanalysis of Cassini INMS Enceladus Plume Mass Spectra (E2-E21): Ti-Wall H2 Artifact Separation, Trace-Gas Upper Limits, and Methanogenesis Disequilibrium}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25159210},
  url          = {https://doi.org/10.5281/zenodo.25159210}
}
```

## License

- Documentation, protocols, and derived result tables: **CC-BY-4.0**
- Source code and tests: **MIT**
- See [`LICENSE`](LICENSE) for details.
