"""Export upstream-regulator results: CSVs, pickle, markdown, and PDF.

Writes the standard artefacts to ``output_dir`` and invokes the PDF
generator if reportlab is available.

Example:
    python export_all.py --results regulator_results/analysis_object.pkl \\
        --out-dir regulator_results
"""

from __future__ import annotations

import argparse
import os
import pickle
import sys
from typing import Optional

try:
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install pandas")


def export_all(results: dict, output_dir: str = "regulator_results") -> None:
    """Persist the standard result bundle."""
    os.makedirs(output_dir, exist_ok=True)
    print(f"Exporting to {output_dir}")
    scores = results.get("regulon_scores")

    if scores is not None and len(scores):
        scores.to_csv(os.path.join(output_dir, "regulon_scores_all.csv"), index=False)
        scores.head(20).to_csv(os.path.join(output_dir, "regulon_scores_top.csv"), index=False)
        print("  → regulon_scores_all.csv, regulon_scores_top.csv")

    de = results.get("de_data", {})
    targets = results.get("target_gene_data", {}) or {}
    de_up_set = set(de.get("de_up", []))
    de_down_set = set(de.get("de_down", []))
    overlaps_rows = []
    for tf_name, df in targets.items():
        if df is None or len(df) == 0:
            continue
        gene_col = "gene" if "gene" in df.columns else df.columns[0]
        for g in df[gene_col].astype(str):
            if g in de_up_set:
                overlaps_rows.append({"tf": tf_name, "gene": g, "de_status": "up"})
            elif g in de_down_set:
                overlaps_rows.append({"tf": tf_name, "gene": g, "de_status": "down"})
    if overlaps_rows:
        pd.DataFrame(overlaps_rows).to_csv(
            os.path.join(output_dir, "target_overlaps.csv"), index=False
        )
        print("  → target_overlaps.csv")

    for key, fname in (
        ("enrichment_results_up", "enrichment_up.csv"),
        ("enrichment_results_down", "enrichment_down.csv"),
    ):
        res = results.get(key)
        if res is None:
            continue
        df = res.get("enrichment_results") if isinstance(res, dict) else res
        if df is not None and len(df):
            df.to_csv(os.path.join(output_dir, fname), index=False)
            print(f"  → {fname}")

    with open(os.path.join(output_dir, "analysis_object.pkl"), "wb") as f:
        pickle.dump(results, f, protocol=pickle.HIGHEST_PROTOCOL)
    print("  → analysis_object.pkl")

    md = os.path.join(output_dir, "summary_report.md")
    with open(md, "w") as f:
        meta = results.get("metadata", {}) or {}
        params = results.get("parameters", {}) or {}
        f.write("# Upstream Regulator Analysis — Summary\n\n")
        f.write("## Inputs\n\n")
        f.write(f"- DE genes: **{meta.get('n_de_total', '?')}** "
                f"(up={meta.get('n_de_up', '?')}, down={meta.get('n_de_down', '?')})\n")
        f.write(f"- Background: {meta.get('n_background', '?')} genes\n")
        f.write(f"- Genome: {params.get('genome', '?')}\n")
        f.write(f"- DE thresholds: padj<{params.get('padj_threshold', '?')}, "
                f"|log2FC|>{params.get('log2fc_threshold', '?')}\n\n")
        f.write("## Pipeline\n\n")
        f.write(f"- TFs surviving enrichment: {meta.get('n_tfs_enriched', '?')}\n")
        f.write(f"- TFs with target data:     {meta.get('n_tfs_with_targets', '?')}\n")
        f.write(f"- TFs scored:               {meta.get('n_tfs_scored', '?')}\n\n")
        f.write("## Top regulators (by regulatory score)\n\n")
        if scores is not None and len(scores):
            top = scores.head(15)
            f.write(top[["tf", "regulatory_score", "direction",
                         "fisher_pvalue", "chip_best_qvalue",
                         "n_targets_de_total", "concordance"]].to_markdown(index=False))
            f.write("\n")
    print("  → summary_report.md")

    try:
        from .generate_report import generate_pdf_report  # type: ignore
    except Exception:
        try:
            from generate_report import generate_pdf_report  # type: ignore
        except Exception:
            generate_pdf_report = None  # type: ignore
    if generate_pdf_report is not None:
        try:
            generate_pdf_report(results, output_dir=output_dir)
        except Exception as exc:
            print(f"  PDF skipped: {exc}")
    else:
        print("  PDF skipped: generate_report not importable (install reportlab)")

    print("=== Export Complete ===")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", required=True)
    parser.add_argument("--out-dir", default="regulator_results")
    args = parser.parse_args()
    with open(args.results, "rb") as f:
        results = pickle.load(f)
    export_all(results, output_dir=args.out_dir)


if __name__ == "__main__":
    main()
