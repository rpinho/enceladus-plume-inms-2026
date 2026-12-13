"""Generate clean human-readable markdown report from results/real_flybys_results.json."""
from __future__ import annotations

import json
from pathlib import Path


def main() -> None:
    repo = Path(__file__).resolve().parent.parent
    d = json.loads((repo / "results" / "real_flybys_results.json").read_text(encoding="utf-8"))

    lines = ["# Real NASA PDS Cassini INMS Enceladus Plume Unblinded Results\n"]
    lines.append(f"Unblinded spectra count: **{len(d['flybys'])}** (`{', '.join(d['flybys'].keys())}`)\n")

    for k, f in d["flybys"].items():
        c = f["SolverC_Physics"]
        a = f["SolverA_NNLS"]
        b = f["SolverB_LASSO"]
        lines.append(
            f"\n## {k} (v={f['v_kms']} km/s, min_alt={f['min_alt_km']} km, "
            f"n_ch={f['n_valid_channels']}, C2_rows={f['n_c2_crossover_rows']}, "
            f"cens={f['n_censored_rows']}, mz18={f['total_plume_counts_mz18']:.0f}, "
            f"mz2={f['total_plume_counts_mz2']:.0f})"
        )
        lines.append(
            f"- Reduced deviance/chi2: Solver A = `{a['chi2_red']:.2f}`, "
            f"Solver B = `{b['chi2_red']:.2f}`, Solver C = `{c['chi2_red']:.2f}` | "
            f"Solver C `alpha_wall = {c['wall_h2_alpha']:.5f}` | "
            f"Apparent H2/H2O (no wall) = `{100*f['apparent_h2_h2o_nowall']:.3f}%`\n"
        )
        lines.append("| Species | C mix (%) | C Z | C 95% CI / UL (%) | A mix (%) | B mix (%) |")
        lines.append("|---|---:|---:|---:|---:|---:|")
        for sp, vals in c["species"].items():
            if sp == "H2O":
                continue
            va = a["species"][sp]
            vb = b["species"][sp]
            if vals["z_score"] >= 2.0 or sp in (
                "H2", "CH4", "CO2", "NH3", "CO", "N2", "HCN", "H2S", "PH3", "CH3OH",
                "C2H2", "C2H4", "C2H6", "C3H6", "C3H8", "C4H6", "C4H10", "C6H6", "O2", "AR",
            ):
                lines.append(
                    f"| {sp} | {100*vals['mixing_ratio']:.4f} | {vals['z_score']:.2f} | "
                    f"[{100*vals['ci_low']:.4f}, {100*vals['ci_high']:.4f}] | "
                    f"{100*va['mixing_ratio']:.4f} | {100*vb['mixing_ratio']:.4f} |"
                )

    lines.append("\n## Multi-Flyby Ti-Wall H2 Regression (CSN)\n")
    reg = d["multi_flyby_h2_wall_regression"]
    lines.append("```json\n" + json.dumps(reg, indent=2) + "\n```")

    lines.append("\n## Methanogenesis Chemical Disequilibrium (Delta G_r)\n")
    lines.append("```json\n" + json.dumps(d["thermodynamics_methanogenesis"], indent=2) + "\n```")

    out_path = repo / "results" / "real_flybys_report.md"
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
