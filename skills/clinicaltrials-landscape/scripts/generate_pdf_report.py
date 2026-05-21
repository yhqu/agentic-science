"""Render the landscape PDF report with reportlab.

Mirrors the 24-section markdown report. Heavy lifting (data shaping) is shared
with generate_report.py; the PDF builder focuses on layout.
"""

from __future__ import annotations

import datetime as dt
import os
import sys
from typing import Any, Dict, Optional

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

try:
    from .disease_config import (get_disease_name, get_disease_short,
                                  get_executive_highlights,
                                  get_highlight_mechanisms,
                                  get_indication_categories)
except ImportError:
    from disease_config import (get_disease_name, get_disease_short,
                                 get_executive_highlights,
                                 get_highlight_mechanisms,
                                 get_indication_categories)


def generate_pdf_report(trials_df: pd.DataFrame,
                        parameters: Dict[str, Any],
                        output_dir: str = "landscape_results",
                        config: Optional[Dict[str, Any]] = None,
                        output_file: str = "landscape_report.pdf") -> str:
    """Render landscape_report.pdf and return the path."""
    os.makedirs(output_dir, exist_ok=True)
    pdf_path = os.path.join(output_dir, output_file)

    doc = SimpleDocTemplate(pdf_path, pagesize=LETTER,
                            leftMargin=0.6 * inch, rightMargin=0.6 * inch,
                            topMargin=0.7 * inch, bottomMargin=0.7 * inch)
    styles = _styles()
    elements = []

    title = get_disease_name(config, "Clinical Trial") + " landscape"
    short = get_disease_short(config)
    if short:
        title += f" ({short})"
    elements.append(Paragraph(title, styles["Title"]))
    elements.append(Paragraph(
        f"Generated {dt.date.today().isoformat()} — {len(trials_df)} trials",
        styles["Subtitle"]))
    elements.append(Spacer(1, 0.2 * inch))

    elements.append(Paragraph("Executive summary", styles["Heading"]))
    elements.append(_summary_table(trials_df))
    for note in get_executive_highlights(config):
        elements.append(Paragraph(f"- {note}", styles["Body"]))
    elements.append(Spacer(1, 0.2 * inch))

    overview_png = os.path.join(output_dir, "landscape_overview.png")
    _embed_image(elements, overview_png,
                  "Landscape overview (six panels)", styles)

    elements.append(PageBreak())
    elements.append(Paragraph("Mechanism × phase table", styles["Heading"]))
    elements.append(_mech_phase_table(trials_df))
    elements.append(Spacer(1, 0.2 * inch))

    elements.append(Paragraph("Top sponsors", styles["Heading"]))
    elements.append(_top_sponsors_table(trials_df))
    elements.append(Spacer(1, 0.2 * inch))

    cats = get_indication_categories(config)
    if cats:
        elements.append(Paragraph("Indication categories", styles["Heading"]))
        elements.append(_indication_table(trials_df, cats))
        elements.append(Spacer(1, 0.2 * inch))

    highlights = get_highlight_mechanisms(config)
    for mech in highlights:
        sub = trials_df[trials_df["mechanism"] == mech]
        if sub.empty:
            continue
        elements.append(Paragraph(f"Mechanism focus: {mech}", styles["Heading"]))
        rows = [["NCT", "Title", "Phase", "Sponsor"]]
        for _, row in sub.head(15).iterrows():
            rows.append([row["nct_id"],
                         (row["brief_title"] or "")[:60],
                         row["phase_normalized"],
                         row["sponsor_normalized"] or ""])
        elements.append(Table(rows, hAlign="LEFT", style=_table_style()))
        elements.append(Spacer(1, 0.2 * inch))

    elements.append(PageBreak())
    elements.append(Paragraph("Geography & design", styles["Heading"]))
    supp_png = os.path.join(output_dir, "landscape_supplementary.png")
    _embed_image(elements, supp_png,
                  "Supplementary panels (country, design, enrollment, funnel)",
                  styles, max_width=6.5)

    elements.append(Paragraph("Data notes", styles["Heading"]))
    notes = [
        f"Snapshot: {dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')}",
        f"Query: {parameters}",
        "Mechanism classification depends on the disease config; missing "
        "molecules will be labelled Other Biologic or Unclassified.",
        "Sponsor normalization is best-effort; extend SPONSOR_NORMALIZATION "
        "in compile_trials.py for additional variants.",
    ]
    for note in notes:
        elements.append(Paragraph(f"- {note}", styles["Body"]))

    doc.build(elements)
    return pdf_path


# ---------- helpers ----------

def _styles():
    base = getSampleStyleSheet()
    base.add(ParagraphStyle(name="Heading",
                             parent=base["Heading2"],
                             spaceAfter=6,
                             textColor=colors.HexColor("#2E86C1")))
    base.add(ParagraphStyle(name="Subtitle",
                             parent=base["BodyText"],
                             textColor=colors.HexColor("#5D6D7E"),
                             italic=True))
    base.add(ParagraphStyle(name="Body",
                             parent=base["BodyText"],
                             leading=14, spaceAfter=6))
    return base


def _table_style() -> TableStyle:
    return TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#34495E")),
        ("TEXTCOLOR",  (0, 0), (-1, 0), colors.whitesmoke),
        ("ALIGN",      (0, 0), (-1, -1), "LEFT"),
        ("FONTNAME",   (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE",   (0, 0), (-1, -1), 8),
        ("BOTTOMPADDING", (0, 0), (-1, 0), 5),
        ("GRID",       (0, 0), (-1, -1), 0.25, colors.grey),
    ])


def _summary_table(df: pd.DataFrame) -> Table:
    rows = [["Metric", "Value"]]
    rows.extend([
        ["Trials",                 len(df)],
        ["Mechanisms",             df["mechanism"].nunique()],
        ["Sponsors",               df["sponsor_normalized"].nunique()],
        ["Industry-sponsored",     int(df["is_industry"].sum())],
        ["Combination therapies",  int(df["is_combination"].sum())],
        ["Biosimilar trials",      int(df["is_biosimilar"].sum())],
        ["Pediatric trials",       int(df["is_pediatric"].sum())],
    ])
    table = Table([[str(c) for c in row] for row in rows], hAlign="LEFT")
    table.setStyle(_table_style())
    return table


def _mech_phase_table(df: pd.DataFrame) -> Table:
    pivot = pd.crosstab(df["mechanism"], df["phase_normalized"])
    pivot["Total"] = pivot.sum(axis=1)
    pivot = pivot.sort_values("Total", ascending=False).head(15)
    header = ["Mechanism"] + list(pivot.columns)
    rows = [header]
    for mech, row in pivot.iterrows():
        rows.append([str(mech)] + [str(int(v)) for v in row.values])
    table = Table(rows, hAlign="LEFT")
    table.setStyle(_table_style())
    return table


def _top_sponsors_table(df: pd.DataFrame) -> Table:
    counts = df["sponsor_normalized"].value_counts().head(15)
    rows = [["Sponsor", "Trials"]]
    for sponsor, count in counts.items():
        rows.append([str(sponsor or "(unknown)"), str(count)])
    table = Table(rows, hAlign="LEFT")
    table.setStyle(_table_style())
    return table


def _indication_table(df: pd.DataFrame, cats: Dict[str, list]) -> Table:
    rows = [["Indication group", "Trials"]]
    for cat, keywords in cats.items():
        mask = df["conditions_str"].str.lower().apply(
            lambda txt: any(k.lower() in txt for k in keywords))
        rows.append([cat, str(int(mask.sum()))])
    table = Table(rows, hAlign="LEFT")
    table.setStyle(_table_style())
    return table


def _embed_image(elements, path: str, caption: str, styles,
                 max_width: float = 6.5) -> None:
    if not os.path.exists(path):
        elements.append(Paragraph(f"<i>{caption} — image not generated.</i>",
                                  styles["Body"]))
        return
    elements.append(Image(path, width=max_width * inch,
                          height=max_width * 0.6 * inch,
                          kind="proportional"))
    elements.append(Paragraph(f"<i>{caption}</i>", styles["Body"]))
    elements.append(Spacer(1, 0.15 * inch))


def main() -> None:
    print("generate_pdf_report is a library module — import it from Python.")


if __name__ == "__main__":
    main()
