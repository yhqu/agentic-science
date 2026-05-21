"""PDF report generator for pySCENIC results.

Produces a four-section PDF — Introduction, Methods, Results (with the
top regulon table and figures if present in the output directory),
Conclusions. Requires reportlab; gracefully skips if missing.

Example:
    python generate_report.py --regulons regulons.pkl --aucell aucell.csv \\
        --out-dir scenic_results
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

try:
    import pandas as pd
except ImportError:
    pd = None  # type: ignore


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


def _embed(elements, path, caption, styles, max_w=6.0):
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


def generate_pdf_report(
    regulons,
    auc_matrix,
    auc_summary,
    output_dir: str = "scenic_results",
    output_file: Optional[str] = None,
):
    """Build a single-PDF Introduction/Methods/Results/Conclusions report."""
    if not HAS_REPORTLAB:
        print("  reportlab not installed — PDF skipped (markdown report still written)")
        return None
    if output_file is None:
        output_file = os.path.join(output_dir, "scenic_analysis_report.pdf")
    if pd is None:
        sys.exit("Install pandas: pip install pandas")

    styles = _styles()
    el = []

    el += [
        Spacer(1, 0.8 * inch),
        Paragraph("pySCENIC Analysis Report", styles["RT"]),
        Paragraph("Gene regulatory network inference and per-cell TF activity", styles["RS"]),
        Paragraph(datetime.now().strftime("%B %d, %Y"), styles["RS"]),
        HRFlowable(width="80%", thickness=1, color=colors.HexColor(_PRIMARY), spaceBefore=10, spaceAfter=18),
    ]

    el.append(Paragraph("1. Introduction", styles["RH"]))
    el.append(Paragraph(
        "pySCENIC infers transcription-factor regulons from single-cell RNA-seq by "
        "combining co-expression-based candidate inference (GRNBoost2), motif-based "
        "validation (cisTarget) and per-cell scoring (AUCell). The output is a set "
        "of motif-supported TF→target sets and a cells × regulons activity matrix.",
        styles["RB"],
    ))

    el.append(Paragraph("2. Methods", styles["RH"]))
    el.append(Paragraph(
        "Three stages: (i) GRNBoost2 random-forest regression of each gene against all "
        "TFs to enumerate candidate TF→target pairs; (ii) cisTarget enrichment of TF "
        "motifs in the ±10 kb cis-regulatory regions of candidate targets, retaining "
        "only motif-supported pairs as regulons; (iii) AUCell area-under-recovery-curve "
        "scoring of each regulon in each cell's ranked transcriptome.",
        styles["RB"],
    ))

    el.append(Paragraph("3. Results", styles["RH"]))
    el.append(Paragraph(
        f"<b>{len(regulons)}</b> regulons were identified; <b>{auc_matrix.shape[0]:,}</b> "
        f"cells were scored.",
        styles["RB"],
    ))

    top = auc_summary.head(15)
    rows = [
        [str(i + 1),
         str(r["regulon"]),
         f"{float(r['mean_activity']):.3f}",
         f"{float(r['std_activity']):.3f}",
         f"{int(r['n_active_cells'])}"]
        for i, (_, r) in enumerate(top.iterrows())
    ]
    el.append(_table(["#", "Regulon", "Mean AUC", "SD", "Active cells"],
                     rows,
                     col_widths=[0.5*inch, 2.5*inch, 1.1*inch, 1.0*inch, 1.4*inch]))
    el.append(Spacer(1, 0.15 * inch))

    for fname, caption in [
        ("plots/regulon_heatmap.png",
         "<b>Figure 1.</b> Top-N most variable regulons (z-scored AUC across cells)."),
        ("plots/regulon_network.png",
         "<b>Figure 2.</b> TF → target network for the top regulons."),
        ("plots/regulon_umaps.png",
         "<b>Figure 3.</b> Per-regulon activity on UMAP."),
    ]:
        p = os.path.join(output_dir, fname)
        _embed(el, p, caption, styles)

    el.append(PageBreak())
    el.append(Paragraph("4. Conclusions", styles["RH"]))
    el.append(Paragraph(
        "Regulons whose activity is strongly cell-type-specific are candidate "
        "regulators worth follow-up. Cross-validate with ChIP-seq, perturbation "
        "data, or independent scRNA-seq datasets before claiming a regulatory "
        "mechanism. Regulons with very few targets (<10) or driven by poorly "
        "characterized TFs should be treated as hypotheses, not findings.",
        styles["RB"],
    ))

    el += [
        Spacer(1, 0.4 * inch),
        HRFlowable(width="60%", thickness=0.5, color=colors.HexColor(_MED), spaceBefore=8, spaceAfter=8),
        Paragraph(
            f"Generated by grn-pyscenic skill | {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
            styles["RF"],
        ),
    ]

    doc = SimpleDocTemplate(
        output_file, pagesize=letter,
        leftMargin=0.75 * inch, rightMargin=0.75 * inch,
        topMargin=0.75 * inch, bottomMargin=0.75 * inch,
        title="pySCENIC Analysis Report",
    )
    doc.build(el)
    print(f"  → {os.path.basename(output_file)}")
    return output_file


def main() -> None:
    if not HAS_REPORTLAB:
        sys.exit("Install with: pip install reportlab")
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--regulons", required=True)
    parser.add_argument("--aucell", required=True)
    parser.add_argument("--summary", default=None)
    parser.add_argument("--out-dir", default="scenic_results")
    args = parser.parse_args()

    with open(args.regulons, "rb") as f:
        regulons = pickle.load(f)
    auc = pd.read_parquet(args.aucell) if args.aucell.endswith(".parquet") \
        else pd.read_csv(args.aucell, index_col=0)
    summary = pd.read_csv(args.summary) if args.summary else pd.DataFrame({
        "regulon": auc.columns,
        "mean_activity": auc.mean().values,
        "std_activity":  auc.std().values,
        "max_activity":  auc.max().values,
        "n_active_cells": (auc > auc.mean()).sum().values,
    }).sort_values("mean_activity", ascending=False)
    generate_pdf_report(regulons, auc, summary, output_dir=args.out_dir)


if __name__ == "__main__":
    main()
