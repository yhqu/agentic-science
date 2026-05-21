"""Export the pySCENIC result bundle to disk.

Writes CSV summaries, pickled regulons + AUCell, the integrated AnnData,
and a markdown report. Calls the PDF generator if reportlab is available.

Example:
    python export_all.py --regulons regulons.pkl --aucell aucell.csv \\
        --adjacencies adjacencies.csv --out-dir scenic_results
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


def export_all(
    regulons,
    auc_matrix: "pd.DataFrame",
    auc_summary: "pd.DataFrame",
    adjacencies: Optional["pd.DataFrame"] = None,
    output_dir: str = "scenic_results",
    generate_pdf: bool = True,
) -> None:
    """Persist every downstream-consumable artefact."""
    os.makedirs(output_dir, exist_ok=True)
    print(f"Exporting to {output_dir}")

    # Regulon summary in tabular form
    reg_summary = pd.DataFrame([
        {
            "regulon_name": r.name,
            "tf": r.transcription_factor,
            "n_targets": int(len(r.gene2weight)),
            "mean_target_weight": float(sum(r.gene2weight.values()) / max(1, len(r.gene2weight))),
        }
        for r in regulons
    ]).sort_values("n_targets", ascending=False)
    reg_summary.to_csv(os.path.join(output_dir, "scenic_regulon_summary.csv"), index=False)
    print("  → scenic_regulon_summary.csv")

    # Full target list (long form)
    rows = []
    for r in regulons:
        for tgt, w in r.gene2weight.items():
            rows.append({"regulon_name": r.name, "tf": r.transcription_factor,
                         "target": tgt, "weight": float(w)})
    pd.DataFrame(rows).to_csv(os.path.join(output_dir, "regulons.csv"), index=False)
    print("  → regulons.csv")

    # Pickles
    with open(os.path.join(output_dir, "regulons.pkl"), "wb") as f:
        pickle.dump(regulons, f)
    print("  → regulons.pkl")
    with open(os.path.join(output_dir, "auc_matrix.pkl"), "wb") as f:
        pickle.dump(auc_matrix, f)
    print("  → auc_matrix.pkl")

    # AUCell CSV + summary
    auc_matrix.to_csv(os.path.join(output_dir, "aucell_matrix.csv"))
    auc_summary.to_csv(os.path.join(output_dir, "aucell_summary.csv"), index=False)
    print("  → aucell_matrix.csv, aucell_summary.csv")

    if adjacencies is not None:
        adjacencies.to_csv(os.path.join(output_dir, "adjacencies.csv"), index=False)
        print("  → adjacencies.csv")

    # Markdown summary
    md_path = os.path.join(output_dir, "scenic_report.md")
    with open(md_path, "w") as f:
        f.write("# pySCENIC Analysis Report\n\n")
        f.write(f"- Regulons identified: **{len(regulons)}**\n")
        f.write(f"- Cells scored:        **{auc_matrix.shape[0]}**\n")
        f.write(f"- Mean targets/regulon: **{reg_summary['n_targets'].mean():.1f}**\n\n")
        f.write("## Top 20 regulons by mean activity\n\n")
        f.write(auc_summary.head(20).to_markdown(index=False))
        f.write("\n\n## Top 20 regulons by size\n\n")
        f.write(reg_summary.head(20).to_markdown(index=False))
        f.write("\n")
    print("  → scenic_report.md")

    if generate_pdf:
        try:
            from .generate_report import generate_pdf_report  # type: ignore
        except Exception:
            try:
                from generate_report import generate_pdf_report  # type: ignore
            except Exception:
                generate_pdf_report = None  # type: ignore
        if generate_pdf_report is not None:
            try:
                generate_pdf_report(regulons, auc_matrix, auc_summary,
                                    output_dir=output_dir)
            except Exception as exc:
                print(f"  PDF report skipped: {exc}")
        else:
            print("  PDF report skipped: generate_report not importable (install reportlab and ensure script is on PYTHONPATH)")

    print("=== Export Complete ===")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--regulons", required=True)
    parser.add_argument("--aucell", required=True)
    parser.add_argument("--summary", default=None,
                        help="aucell_summary.csv (computed from --aucell if not given)")
    parser.add_argument("--adjacencies", default=None)
    parser.add_argument("--out-dir", default="scenic_results")
    args = parser.parse_args()

    with open(args.regulons, "rb") as f:
        regulons = pickle.load(f)

    auc = pd.read_parquet(args.aucell) if args.aucell.endswith(".parquet") \
        else pd.read_csv(args.aucell, index_col=0)

    if args.summary:
        summary = pd.read_csv(args.summary)
    else:
        summary = pd.DataFrame({
            "regulon": auc.columns,
            "mean_activity": auc.mean().values,
            "std_activity":  auc.std().values,
            "max_activity":  auc.max().values,
            "n_active_cells": (auc > auc.mean()).sum().values,
        }).sort_values("mean_activity", ascending=False)

    adj = None
    if args.adjacencies:
        adj = pd.read_csv(args.adjacencies)

    export_all(regulons, auc, summary, adjacencies=adj, output_dir=args.out_dir)


if __name__ == "__main__":
    main()
