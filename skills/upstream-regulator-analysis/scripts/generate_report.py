"""PDF report for upstream-regulator analysis.

Produces an Introduction/Methods/Results/Conclusions PDF with the top
regulator table and embedded figures. Requires reportlab; skips gracefully
if absent.

Example:
    python generate_report.py --results analysis_object.pkl --out-dir regulator_results
"""

from __future__ import annotations

import argparse
import os
import pickle
import sys
from datetime import datetime
from typing import Optional

try:
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import letter
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    from reportlab.lib.units import inch
    from reportlab.lib.enums import TA_CENTER
    from reportlab.platypus import (
        SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image, PageBreak,
        HRFlowable,
    )
    HAS_REPORTLAB = True
except ImportError:
    HAS_REPORTLAB = False


_PRIMARY = "#1B4F72"
_DARK    = "#2C3E50"
_LIGHT   = "#F2F3F4"
_MED     = "#BDC3C7"


def _styles():
    s = getSampleStyleSheet()
    s.add(ParagraphStyle("RT", parent=s["Title"],   fontSize=24, textColor=colors.HexColor(_PRIMARY), alignment=TA_CENTER, fontName="Helvetica-Bold"))
    s.add(ParagraphStyle("RS", parent=s["Normal"],  fontSize=12, textColor=colors.HexColor(_DARK),    alignment=TA_CENTER, spaceAfter=18))
    s.add(ParagraphStyle("RH", parent=s["Heading1"], fontSize=16, textColor=colors.HexColor(_PRIMARY), spaceBefore=18, spaceAfter=8, fontName="Helvetica-Bold"))
    s.add(ParagraphStyle("RB", parent=s["Normal"],  fontSize=10, textColor=colors.HexColor(_DARK), leading=14, spaceAfter=6))
    s.add(ParagraphStyle("RC", parent=s["Normal"],  fontSize=9,  textColor=colors.HexColor(_DARK), alignment=TA_CENTER, spaceAfter=12, fontName="Helvetica-Oblique"))
    s.add(ParagraphStyle("RF", parent=s["Normal"],  fontSize=8,  textColor=colors.HexColor(_MED),  alignment=TA_CENTER))
    return s


def _table(header, rows, col_widths=None):
    data = [header] + rows
    cmds = [
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor(_PRIMARY)),
        ("TEXTCOLOR",  (0, 0), (-1, 0), colors.white),
        ("FONTNAME",   (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE",   (0, 0), (-1, -1), 9),
        ("GRID",       (0, 0), (-1, -1), 0.5, colors.HexColor(_MED)),
        ("VALIGN",     (0, 0), (-1, -1), "MIDDLE"),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
    ]
    for i in range(2, len(data), 2):
        cmds.append(("BACKGROUND", (0, i), (-1, i), colors.HexColor(_LIGHT)))
    t = Table(data, colWidths=col_widths, repeatRows=1)
    t.setStyle(TableStyle(cmds))
    return t


def _embed(elements, path, caption, styles, max_w=6.5):
    if not os.path.exists(path):
        elements.append(Paragraph(f"<i>[Missing figure: {os.path.basename(path)}]</i>", styles["RB"]))
        return
    img = Image(path)
    asp = img.imageHeight / img.imageWidth
    w = min(max_w * inch, 6.5 * inch)
    h = w * asp
    if h > 5.0 * inch:
        h = 5.0 * inch
        w = h / asp
    img.drawWidth, img.drawHeight = w, h
    elements.append(img)
    elements.append(Paragraph(caption, styles["RC"]))


def generate_pdf_report(results: dict, output_dir: str = "regulator_results",
                        output_file: Optional[str] = None):
    """Build the PDF report."""
    if not HAS_REPORTLAB:
        print("  reportlab not installed — PDF skipped (markdown report still written)")
        return None
    if output_file is None:
        output_file = os.path.join(output_dir, "analysis_report.pdf")

    try:
        import pandas as pd  # noqa
    except ImportError:
        sys.exit("Install pandas: pip install pandas")

    styles = _styles()
    el = []
    scores = results.get("regulon_scores")
    meta = results.get("metadata", {}) or {}
    params = results.get("parameters", {}) or {}

    el += [
        Spacer(1, 0.8 * inch),
        Paragraph("Upstream Regulator Analysis", styles["RT"]),
        Paragraph("ChIP-Atlas peak enrichment × differential expression", styles["RS"]),
        Paragraph(datetime.now().strftime("%B %d, %Y"), styles["RS"]),
        HRFlowable(width="80%", thickness=1, color=colors.HexColor(_PRIMARY), spaceBefore=10, spaceAfter=18),
    ]

    el.append(Paragraph("1. Introduction", styles["RH"]))
    el.append(Paragraph(
        "Identifies transcription factors whose binding patterns (from "
        "ChIP-Atlas) best explain a differential expression result. Each TF "
        "is scored by combining binding enrichment, target-DE overlap, and "
        "directional concordance into a single regulatory score.",
        styles["RB"],
    ))

    el.append(Paragraph("2. Methods", styles["RH"]))
    el.append(Paragraph(
        "Up- and down-regulated DE genes are submitted separately to the "
        "ChIP-Atlas Enrichment API. Top enriched TFs have their target "
        "gene tables downloaded. For each TF, a Fisher's exact test "
        "assesses target-DE overlap; the dominant direction yields an "
        "activator/repressor/mixed label. The combined regulatory score is "
        "-log10(Fisher p) × concordance × -log10(ChIP q).",
        styles["RB"],
    ))
    if params:
        param_rows = [[k, str(v)] for k, v in params.items()]
        el.append(_table(["Parameter", "Value"], param_rows,
                         col_widths=[2.5 * inch, 4.0 * inch]))
        el.append(Spacer(1, 0.15 * inch))

    el.append(Paragraph("3. Results", styles["RH"]))
    el.append(Paragraph(
        f"<b>{meta.get('n_de_total', '?')}</b> DE genes were tested "
        f"(<b>{meta.get('n_de_up', '?')}</b> up, "
        f"<b>{meta.get('n_de_down', '?')}</b> down). "
        f"<b>{meta.get('n_tfs_enriched', '?')}</b> TFs reached the enrichment "
        f"threshold; <b>{meta.get('n_tfs_scored', '?')}</b> were scored.",
        styles["RB"],
    ))
    if scores is not None and len(scores):
        top = scores.head(15)
        rows = [
            [str(i + 1),
             str(r["tf"]),
             f"{float(r['regulatory_score']):.1f}",
             str(r["direction"]),
             f"{int(r['n_targets_de_total'])}",
             f"{float(r['concordance']):.2f}",
             f"{float(r['chip_best_qvalue']):.2e}"]
            for i, (_, r) in enumerate(top.iterrows())
        ]
        el.append(_table(
            ["#", "TF", "Score", "Direction", "Targets DE", "Conc.", "ChIP q"],
            rows,
            col_widths=[0.4*inch, 1.0*inch, 0.8*inch, 1.0*inch, 0.9*inch, 0.7*inch, 1.0*inch],
        ))
        el.append(Spacer(1, 0.15 * inch))

    for fname, caption in [
        ("upstream_regulators_top_regulators.png",
         "<b>Figure 1.</b> Top TFs ranked by combined regulatory score; color indicates direction."),
        ("upstream_regulators_target_overlap.png",
         "<b>Figure 2.</b> Per-TF bound targets classified by DE direction."),
        ("upstream_regulators_evidence_scatter.png",
         "<b>Figure 3.</b> ChIP-Atlas q vs Fisher p for each TF; bubble size ∝ regulatory score."),
        ("upstream_regulators_heatmap.png",
         "<b>Figure 4.</b> Z-scored evidence axes per TF (clustered)."),
    ]:
        _embed(el, os.path.join(output_dir, fname), caption, styles)

    el.append(PageBreak())
    el.append(Paragraph("4. Conclusions", styles["RH"]))
    el.append(Paragraph(
        "Top-ranked TFs with consistent direction and strong binding "
        "enrichment are the highest-priority candidates for follow-up. "
        "Cross-check with literature curation (DoRothEA, decoupleR), and "
        "validate the top hit with cell-type-matched ChIP-seq or "
        "perturbation experiments before claiming a regulatory mechanism.",
        styles["RB"],
    ))

    el += [
        Spacer(1, 0.4 * inch),
        HRFlowable(width="60%", thickness=0.5, color=colors.HexColor(_MED), spaceBefore=8, spaceAfter=8),
        Paragraph(
            f"Generated by upstream-regulator-analysis skill | {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
            styles["RF"],
        ),
    ]

    doc = SimpleDocTemplate(
        output_file, pagesize=letter,
        leftMargin=0.75 * inch, rightMargin=0.75 * inch,
        topMargin=0.75 * inch, bottomMargin=0.75 * inch,
        title="Upstream Regulator Analysis Report",
    )
    doc.build(el)
    print(f"  → {os.path.basename(output_file)}")
    return output_file


def main() -> None:
    if not HAS_REPORTLAB:
        sys.exit("Install with: pip install reportlab")
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", required=True)
    parser.add_argument("--out-dir", default="regulator_results")
    args = parser.parse_args()
    with open(args.results, "rb") as f:
        results = pickle.load(f)
    generate_pdf_report(results, output_dir=args.out_dir)


if __name__ == "__main__":
    main()
