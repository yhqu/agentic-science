"""Assemble the final Markdown report from synthesis + narrative.

Inputs:
    --search PATH         preclinical_search_results.csv
    --extraction PATH     experiment_extraction.csv
    --synthesis PATH      analysis_object.pkl
    --output PATH         Markdown output file
    --include-narrative   Whether to embed the prose narrative (default true)

Outputs:
    Single Markdown report combining synthesis tables, narrative, paper list.

Example:
    python generate_report.py --search out/search.csv \
        --extraction out/extr.csv --synthesis out/analysis_object.pkl \
        --output out/preclinical_synthesis_report.md
"""

from __future__ import annotations

import argparse
import pickle
import sys
from pathlib import Path
from typing import Any

try:
    import pandas as pd
except ImportError:
    sys.exit("Install pandas with: pip install pandas")


def _format_table(rows: list[tuple[str, int]]) -> str:
    if not rows:
        return "_None._\n"
    out = ["| Term | Papers |", "|---|---|"]
    for term, n in rows:
        out.append(f"| {term} | {n} |")
    return "\n".join(out) + "\n"


def build_report(
    search_df: pd.DataFrame,
    extraction_df: pd.DataFrame,
    synthesis: dict[str, Any],
    include_narrative: bool = True,
) -> str:
    """Build the final Markdown report string."""
    target  = synthesis.get("target", "")
    disease = synthesis.get("disease", "")

    sections: list[str] = []

    sections.append(
        f"# Preclinical Literature Synthesis: {target} in {disease}\n\n"
        f"Generated: {pd.Timestamp.now().isoformat()}\n"
    )

    sections.append("## Corpus summary\n")
    sections.append(f"- Papers: **{synthesis.get('n_papers', 0)}**")
    sections.append(f"- Type counts: {synthesis.get('type_counts', {})}\n")

    sections.append("## Top cell lines\n")
    sections.append(_format_table(synthesis.get("top_cell_lines", [])))

    sections.append("## Top animal models\n")
    sections.append(_format_table(synthesis.get("top_animal_models", [])))

    sections.append("## Top assay categories\n")
    sections.append(_format_table(synthesis.get("top_assays", [])))

    sections.append("## Top in vivo endpoints\n")
    sections.append(_format_table(synthesis.get("top_endpoints", [])))

    sections.append("## In vitro + in vivo concordance\n")
    conc = synthesis.get("concordance", {})
    n_both = conc.get("in_vitro_and_in_vivo", 0)
    sections.append(f"- Papers reporting both: **{n_both}**\n")
    if n_both > 0:
        sections.append("### Candidate papers for full-text review\n")
        for p in conc.get("papers", []):
            t = p.get("title", "")
            url = p.get("url") or (
                f"https://doi.org/{p.get('doi')}" if p.get("doi") else ""
            )
            sections.append(f"- [{t}]({url})" if url else f"- {t}")
        sections.append("")

    if include_narrative:
        try:
            from narrative_synthesis import narrative
            sections.append("## Narrative synthesis\n")
            sections.append(narrative(synthesis))
        except ImportError:
            sections.append("_Narrative synthesis script not found._\n")

    sections.append("## Full-text insights\n")
    sections.append(
        "_Populate this section after manually reading the top papers above._\n"
    )

    sections.append("## All papers (sorted by date)\n")
    sections.append("| # | Date | Journal | Title | Link |")
    sections.append("|---|---|---|---|---|")
    for i, row in enumerate(search_df.head(200).itertuples(), 1):
        title = getattr(row, "title", "")
        date = getattr(row, "publication_date", "")
        journal = getattr(row, "journal", "")
        url = getattr(row, "url", "") or ""
        link = f"[link]({url})" if url else ""
        sections.append(f"| {i} | {date} | {journal} | {title} | {link} |")

    return "\n".join(sections) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description="Assemble final Markdown report.")
    parser.add_argument("--search", required=True)
    parser.add_argument("--extraction", required=True)
    parser.add_argument("--synthesis", required=True,
                        help="analysis_object.pkl")
    parser.add_argument("--output", required=True)
    parser.add_argument("--no-narrative", action="store_true")
    args = parser.parse_args()

    search_df = pd.read_csv(args.search).fillna("")
    extraction_df = pd.read_csv(args.extraction).fillna("")
    with Path(args.synthesis).open("rb") as fh:
        state = pickle.load(fh)
    synthesis = state["synthesis"] if "synthesis" in state else state

    md = build_report(search_df, extraction_df, synthesis,
                      include_narrative=not args.no_narrative)
    Path(args.output).write_text(md)
    print(f"✓ Report assembled: {args.output}")


if __name__ == "__main__":
    main()
