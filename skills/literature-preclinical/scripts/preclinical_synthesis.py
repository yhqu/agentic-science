"""Synthesize per-paper extraction across the corpus.

Inputs:
    --search PATH         preclinical_search_results.csv
    --extraction PATH     experiment_extraction.csv
    --target STR          Target name (used in narrative)
    --disease STR         Disease name (used in narrative)
    --output-dir DIR      Output directory

Outputs:
    <output_dir>/preclinical_synthesis_report.md
    <output_dir>/analysis_object.pkl

Example:
    python preclinical_synthesis.py --search out/preclinical_search_results.csv \
        --extraction out/experiment_extraction.csv \
        --target "CDK4/6" --disease "TNBC" --output-dir out/
"""

from __future__ import annotations

import argparse
import pickle
import sys
from collections import Counter
from pathlib import Path
from typing import Any

try:
    import pandas as pd
except ImportError:
    sys.exit("Install pandas with: pip install pandas")


def frequency_table(values: list[str], top_n: int = 20) -> list[tuple[str, int]]:
    """Top-N frequency counts from a list of semicolon-separated strings."""
    all_terms: list[str] = []
    for v in values:
        if not v:
            continue
        all_terms.extend([t.strip() for t in str(v).split(";") if t.strip()])
    return Counter(all_terms).most_common(top_n)


def synthesize(
    results: list[dict[str, Any]],
    experiments: list[dict[str, Any]],
    target: str = "",
    disease: str = "",
) -> dict[str, Any]:
    """Produce summary tables and counts across papers."""
    n_papers = len(experiments)
    if n_papers == 0:
        return {"n_papers": 0}

    types = Counter(e["experiment_type"] for e in experiments)
    cell_lines = frequency_table([e["cell_lines"] for e in experiments])
    animal_models = frequency_table([e["animal_models"] for e in experiments])
    assays = frequency_table([e["assay_categories"] for e in experiments])
    endpoints = frequency_table([e["endpoint_categories"] for e in experiments])

    both_papers = [e for e in experiments if e["experiment_type"] == "both"]

    return {
        "target": target,
        "disease": disease,
        "n_papers": n_papers,
        "type_counts": dict(types),
        "top_cell_lines": cell_lines,
        "top_animal_models": animal_models,
        "top_assays": assays,
        "top_endpoints": endpoints,
        "concordance": {
            "in_vitro_and_in_vivo": len(both_papers),
            "papers": [{"title": p["title"],
                        "doi": p["doi"], "url": p["url"]}
                       for p in both_papers],
        },
    }


def _format_table(rows: list[tuple[str, int]]) -> str:
    if not rows:
        return "_None detected._\n"
    lines = ["| Term | Papers |", "|---|---|"]
    for term, n in rows:
        lines.append(f"| {term} | {n} |")
    return "\n".join(lines) + "\n"


def write_report(
    synthesis: dict[str, Any],
    results: list[dict[str, Any]],
    output_path: str | Path,
) -> None:
    lines = [
        f"# Preclinical Literature Synthesis: {synthesis.get('target','')} in "
        f"{synthesis.get('disease','')}",
        "",
        f"Generated: {pd.Timestamp.now().isoformat()}",
        "",
        "## Search Summary",
        f"- Target: **{synthesis.get('target','')}**",
        f"- Disease: **{synthesis.get('disease','')}**",
        f"- Papers in corpus: **{synthesis['n_papers']}**",
        f"- Type counts: {synthesis['type_counts']}",
        "",
        "## Top Cell Lines",
        _format_table(synthesis["top_cell_lines"]),
        "## Top Animal Models",
        _format_table(synthesis["top_animal_models"]),
        "## Top Assay Categories",
        _format_table(synthesis["top_assays"]),
        "## Top In Vivo Endpoints",
        _format_table(synthesis["top_endpoints"]),
        "## In Vitro + In Vivo Concordance",
        f"- {synthesis['concordance']['in_vitro_and_in_vivo']} papers report both.",
        "",
    ]

    if synthesis["concordance"]["in_vitro_and_in_vivo"] > 0:
        lines.append("### Concordant papers")
        lines.append("")
        for p in synthesis["concordance"]["papers"]:
            t = p["title"]
            doi = p["doi"]
            url = p["url"] or (f"https://doi.org/{doi}" if doi else "")
            lines.append(f"- [{t}]({url})" if url else f"- {t}")
        lines.append("")

    lines.extend([
        "## Full-Text Insights",
        "",
        "_Populate this section by reading the top papers and adding per-paper notes._",
        "",
    ])

    Path(output_path).write_text("\n".join(lines))
    print(f"✓ Synthesis report written: {output_path}")


def export(
    results: list[dict[str, Any]],
    experiments: list[dict[str, Any]],
    synthesis: dict[str, Any],
    target: str,
    disease: str,
    output_dir: str | Path,
) -> None:
    """Write report + pickle of the full state."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    write_report(synthesis, results, out / "preclinical_synthesis_report.md")

    state = {
        "target": target,
        "disease": disease,
        "search_results": results,
        "experiments": experiments,
        "synthesis": synthesis,
    }
    pkl_path = out / "analysis_object.pkl"
    with pkl_path.open("wb") as fh:
        pickle.dump(state, fh)
    print(f"=== Export Complete === / state saved at {pkl_path}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Synthesize preclinical extractions.")
    parser.add_argument("--search", required=True)
    parser.add_argument("--extraction", required=True)
    parser.add_argument("--target", default="")
    parser.add_argument("--disease", default="")
    parser.add_argument("--output-dir", default="preclinical_results")
    args = parser.parse_args()

    results = pd.read_csv(args.search).to_dict(orient="records")
    experiments = pd.read_csv(args.extraction).fillna("").to_dict(orient="records")

    synthesis = synthesize(results, experiments, args.target, args.disease)
    export(results, experiments, synthesis, args.target, args.disease,
           args.output_dir)


if __name__ == "__main__":
    main()
