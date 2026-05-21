"""PDF report generator using reportlab.

Builds a multi-section PDF (intro, methods, results, conclusions) with
embedded figures from the trajectory pipeline. If reportlab is missing the
caller catches the ImportError and falls back to SUMMARY.txt only.
"""

from __future__ import annotations

import os
import sys
from typing import Dict, Optional

try:
    import pandas as pd
except ImportError:
    sys.exit("Install pandas: pip install pandas")

try:
    from reportlab.lib.pagesizes import LETTER
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    from reportlab.lib.units import inch
    from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer,
                                    Table, TableStyle, Image, PageBreak)
    from reportlab.lib import colors
except ImportError:
    sys.exit("Install reportlab: pip install reportlab")


def generate_report(data: pd.DataFrame,
                    metadata: pd.DataFrame,
                    results: Dict,
                    output_dir: str = "trajectory_results",
                    output_file: Optional[str] = None) -> str:
    """Render an analysis_report.pdf using reportlab.

    Args:
        data: features x samples DataFrame.
        metadata: sample metadata.
        results: dict returned by run_trajectory_analysis.
        output_dir: directory containing plots and where the PDF lands.
        output_file: filename override (default analysis_report.pdf).

    Returns:
        Path to the rendered PDF.
    """
    output_file = output_file or "analysis_report.pdf"
    pdf_path = os.path.join(output_dir, output_file)

    doc = SimpleDocTemplate(pdf_path, pagesize=LETTER,
                            leftMargin=0.7 * inch, rightMargin=0.7 * inch,
                            topMargin=0.8 * inch, bottomMargin=0.8 * inch)
    styles = _styles()
    elements = []

    elements.append(Paragraph("Disease Progression Trajectory Analysis",
                              styles["Title"]))
    elements.append(Spacer(1, 0.2 * inch))

    elements.append(Paragraph("Introduction", styles["Heading"]))
    elements.append(Paragraph(_introduction_text(results), styles["Body"]))
    elements.append(Spacer(1, 0.15 * inch))

    elements.append(Paragraph("Methods", styles["Heading"]))
    elements.append(Paragraph(_methods_text(results), styles["Body"]))
    elements.append(Spacer(1, 0.15 * inch))

    elements.append(Paragraph("Cohort", styles["Heading"]))
    elements.append(_make_table([
        ["Patients", int(metadata['patient_id'].nunique())],
        ["Samples", metadata.shape[0]],
        ["Features", data.shape[0]],
        ["Method", results.get("method", "n/a")],
        ["Seed features", len(results.get("seed_features", []) or [])],
        ["Within-patient monotonicity", _pretty_float(results.get("monotonicity_score"))],
        ["LOO robustness", _pretty_float(results.get("robustness_score"))],
        ["Trajectory features (q < 0.05)", results.get("n_trajectory_features", 0)],
    ]))
    elements.append(Spacer(1, 0.2 * inch))

    elements.append(PageBreak())
    elements.append(Paragraph("Results", styles["Heading"]))
    for plot in ("patient_trajectories_pca", "patient_progression",
                 "trajectory_heatmap", "trajectory_trends",
                 "pseudotime_vs_stage", "seed_feature_heatmap"):
        _embed_figure(elements, os.path.join(output_dir, plot + ".png"),
                       plot.replace("_", " "), styles)

    trajectory_features = results.get("trajectory_features")
    if trajectory_features is not None and not trajectory_features.empty:
        elements.append(Paragraph("Top trajectory features", styles["Heading"]))
        top = trajectory_features.head(15)
        rows = [["Feature", "Degree", "R^2", "q-value", "Direction"]]
        for _, row in top.iterrows():
            rows.append([
                str(row["feature"]),
                int(row["best_degree"]),
                f"{row['r_squared']:.3f}",
                f"{row['padj']:.2e}",
                row["direction"],
            ])
        elements.append(Table(rows, hAlign="LEFT",
                              style=_default_table_style()))
        elements.append(Spacer(1, 0.2 * inch))

    elements.append(Paragraph("Conclusions", styles["Heading"]))
    elements.append(Paragraph(_conclusions_text(results), styles["Body"]))

    doc.build(elements)
    return pdf_path


def _styles():
    base = getSampleStyleSheet()
    base.add(ParagraphStyle(name="Heading",
                             parent=base["Heading2"],
                             spaceAfter=6, textColor=colors.HexColor("#2E86C1")))
    base.add(ParagraphStyle(name="Body",
                             parent=base["BodyText"],
                             leading=14, spaceAfter=8))
    return base


def _embed_figure(elements: list, image_path: str, caption: str,
                  styles, max_width: float = 6.0) -> None:
    if not os.path.exists(image_path):
        return
    elements.append(Image(image_path, width=max_width * inch,
                          height=max_width * 0.6 * inch,
                          kind="proportional"))
    elements.append(Paragraph(f"<i>{caption}</i>", styles["Body"]))
    elements.append(Spacer(1, 0.15 * inch))


def _make_table(rows: list) -> Table:
    table = Table([["Field", "Value"]] + [[str(k), str(v)] for k, v in rows],
                  hAlign="LEFT")
    table.setStyle(_default_table_style())
    return table


def _default_table_style() -> TableStyle:
    return TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#34495E")),
        ("TEXTCOLOR",  (0, 0), (-1, 0), colors.whitesmoke),
        ("ALIGN",      (0, 0), (-1, -1), "LEFT"),
        ("FONTNAME",   (0, 0), (-1, 0), "Helvetica-Bold"),
        ("BOTTOMPADDING", (0, 0), (-1, 0), 6),
        ("GRID",       (0, 0), (-1, -1), 0.25, colors.grey),
        ("FONTSIZE",   (0, 0), (-1, -1), 9),
    ])


def _introduction_text(results: Dict) -> str:
    method = results.get("method", "the chosen backend")
    return (
        "This report summarises a longitudinal disease-progression analysis run "
        f"with <b>{method}</b>. Each patient sample is placed on a shared "
        "pseudotime axis, features changing along that axis are identified by "
        "polynomial regression, and per-patient progression rates are derived "
        "from the resulting trajectory."
    )


def _methods_text(results: Dict) -> str:
    method = results.get("method", "TimeAx")
    if method == "timeax":
        backend_text = (
            "TimeAx (Frishberg et al., Nat. Commun. 2023) aligns multiple "
            "patient trajectories iteratively using a small set of seed "
            "features, then projects every sample onto the consensus."
        )
    elif method == "lmm":
        backend_text = ("Linear mixed models fit a fixed effect of time "
                         "plus per-patient random intercepts; pseudotime is "
                         "the rescaled fitted timepoint.")
    elif method == "hmm":
        backend_text = ("A left-to-right Gaussian HMM assigns each sample to a "
                         "discrete latent stage; pseudotime is the expected "
                         "state index.")
    else:
        backend_text = ("A fallback identity mapping was used (observed time "
                         "rescaled to [0, 1]).")
    return (
        f"<b>Backend:</b> {backend_text} "
        "<b>Feature tests:</b> for every feature we fit polynomials of degree "
        "1, 2, and 3 against pseudotime and select the best model with nested "
        "F-tests. p-values are adjusted via Benjamini-Hochberg; features with "
        "q < 0.05 enter the trajectory-feature list."
    )


def _conclusions_text(results: Dict) -> str:
    method = results.get("method")
    mono = results.get("monotonicity_score")
    n_traj = results.get("n_trajectory_features", 0)
    quality = "strong" if (mono or 0) > 0.5 else (
        "moderate" if (mono or 0) > 0.3 else "weak")
    return (
        f"With <b>{method}</b> alignment we obtained {n_traj} trajectory-"
        f"associated features and a within-patient monotonicity of {_pretty_float(mono)} "
        f"({quality} signal). Validate the pseudotime against an external "
        "clinical staging or biomarker before claiming biological discovery; "
        "see the validation framework reference for the recommended checks."
    )


def _pretty_float(value):
    if value is None:
        return "n/a"
    try:
        return f"{float(value):.3f}"
    except (TypeError, ValueError):
        return str(value)


def main() -> None:
    print("generate_report is a library module — import it from Python.")


if __name__ == "__main__":
    main()
