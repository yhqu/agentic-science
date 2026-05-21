"""Produce a prose narrative from the synthesis tables.

Use this to add a "Discussion" section to the Markdown report — written from
the frequency counts and concordance numbers, no LLM required.

Inputs:
    --synthesis PATH      pickle file or JSON of synthesis dictionary
    --output PATH         where to write the narrative Markdown chunk

Outputs:
    Markdown text with the narrative paragraphs.

Example:
    python narrative_synthesis.py --synthesis out/analysis_object.pkl \
        --output out/narrative.md
"""

from __future__ import annotations

import argparse
import json
import pickle
import sys
from pathlib import Path
from typing import Any


def _top_term(rows: list[tuple[str, int]]) -> str | None:
    return rows[0][0] if rows else None


def _format_list(rows: list[tuple[str, int]], n: int = 5) -> str:
    if not rows:
        return "_none_"
    parts = [f"{t} ({c})" for t, c in rows[:n]]
    return ", ".join(parts)


def narrative(synthesis: dict[str, Any]) -> str:
    """Render the narrative paragraphs from a synthesis dict."""
    target  = synthesis.get("target", "the target")
    disease = synthesis.get("disease", "the disease")
    n       = synthesis.get("n_papers", 0)
    if n == 0:
        return f"No preclinical papers found for {target} in {disease}.\n"

    types = synthesis.get("type_counts", {})
    n_vitro = types.get("in_vitro", 0) + types.get("both", 0)
    n_vivo  = types.get("in_vivo",  0) + types.get("both", 0)
    n_both  = types.get("both", 0)

    cell_lines    = synthesis.get("top_cell_lines",    [])
    animal_models = synthesis.get("top_animal_models", [])
    assays        = synthesis.get("top_assays",        [])
    endpoints     = synthesis.get("top_endpoints",     [])

    paragraphs: list[str] = []

    paragraphs.append(
        f"This synthesis covers **{n} preclinical papers** on **{target}** in "
        f"**{disease}**. Of these, {n_vitro} reported in vitro experiments, "
        f"{n_vivo} reported in vivo experiments, and {n_both} reported both."
    )

    top_cl = _top_term(cell_lines)
    if top_cl:
        paragraphs.append(
            f"The most-used cell lines were {_format_list(cell_lines, 5)}, with "
            f"**{top_cl}** appearing most frequently. The use of multiple lines "
            f"suggests cross-line replication; reviewers should verify that the "
            f"most frequent lines reflect the disease subtype of interest."
        )

    top_model = _top_term(animal_models)
    if top_model:
        paragraphs.append(
            f"Most commonly reported animal model categories were "
            f"{_format_list(animal_models, 5)}, dominated by **{top_model}** "
            f"models. The relative absence of {_complement(animal_models)} "
            f"is a gap worth noting."
        )

    top_assay = _top_term(assays)
    if top_assay:
        paragraphs.append(
            f"Assay coverage centered on {_format_list(assays, 5)}, with "
            f"**{top_assay}** the most prevalent. Coverage of upstream signaling "
            f"or mechanism assays beyond viability and proliferation may be "
            f"underrepresented."
        )

    top_ep = _top_term(endpoints)
    if top_ep:
        paragraphs.append(
            f"In vivo endpoints were dominated by {_format_list(endpoints, 5)}, "
            f"with **{top_ep}** reported most often. Pharmacokinetic and "
            f"toxicity data appear in {_count_papers(endpoints, ['pharmacokinetics','toxicity'])} "
            f"of the in vivo papers."
        )

    if n_both > 0:
        paragraphs.append(
            f"{n_both} papers report both in vitro and in vivo experiments — "
            f"these are the strongest candidates for full-text review, as "
            f"concordance between in vitro mechanism and in vivo efficacy is "
            f"the most informative preclinical evidence."
        )
    else:
        paragraphs.append(
            "No papers in this corpus reported both in vitro and in vivo "
            "experiments — concordance cannot be assessed from this set alone."
        )

    return "\n\n".join(paragraphs) + "\n"


def _complement(rows: list[tuple[str, int]]) -> str:
    """Return the categories not appearing in the top rows."""
    known = {"xenograft", "pdx", "syngeneic", "transgenic", "metastasis"}
    seen = {t for t, _ in rows}
    missing = sorted(known - seen)
    return ", ".join(missing) if missing else "any other model class"


def _count_papers(rows: list[tuple[str, int]], terms: list[str]) -> int:
    return sum(c for t, c in rows if t in terms)


def main() -> None:
    parser = argparse.ArgumentParser(description="Narrative synthesis from tables.")
    parser.add_argument("--synthesis", required=True,
                        help="Path to pickle or JSON of synthesis dict")
    parser.add_argument("--output", default=None,
                        help="Write Markdown to this path (default: stdout)")
    args = parser.parse_args()

    p = Path(args.synthesis)
    if p.suffix == ".pkl":
        with p.open("rb") as fh:
            state = pickle.load(fh)
        synthesis = state["synthesis"] if "synthesis" in state else state
    elif p.suffix == ".json":
        synthesis = json.loads(p.read_text())
    else:
        sys.exit("--synthesis must be a .pkl or .json file")

    narrative_text = narrative(synthesis)
    if args.output:
        Path(args.output).write_text(narrative_text)
        print(f"✓ Narrative written: {args.output}")
    else:
        print(narrative_text)


if __name__ == "__main__":
    main()
