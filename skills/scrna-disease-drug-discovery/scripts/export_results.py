"""Export all analysis artifacts in one call.

Writes h5ad, per-cell-type CSVs, pathway results, L-R results, genetic evidence,
ranked targets, evidence cards, and a JSON manifest.

Inputs:  AnnData + every results dict + ranked target DataFrame.
Output:  `output_dir` populated with files + a final "=== Export Complete ===" log.
Example:
    python export_results.py --input adata.h5ad --scores ranked_targets.csv \\
        --output-dir results
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime
from pathlib import Path
from typing import Dict, Optional, TYPE_CHECKING

try:
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install pandas")

if TYPE_CHECKING:
    from anndata import AnnData


def _safe(name: str) -> str:
    return name.replace("/", "_").replace(" ", "_")


def export_all(
    adata: "AnnData",
    de_results: Optional[Dict[str, pd.DataFrame]] = None,
    pathway_results: Optional[Dict] = None,
    lr_results: Optional[Dict] = None,
    genetic_results: Optional[Dict] = None,
    scores_df: Optional[pd.DataFrame] = None,
    ot_annotations: Optional[pd.DataFrame] = None,
    output_dir: str = "results",
    compression: str = "lzf",
) -> None:
    """One-shot export of every artifact produced upstream."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    print("Exporting AnnData...")
    adata.write_h5ad(out / "adata_analyzed.h5ad", compression=compression)
    print(f"  ✓ {out / 'adata_analyzed.h5ad'}")

    if de_results:
        print("Exporting per-cell-type DE...")
        for ct, df in de_results.items():
            df.to_csv(out / f"de_results_{_safe(ct)}.csv", index=False)
        print(f"  ✓ {len(de_results)} DE CSVs")

    if pathway_results and "gsea" in pathway_results:
        print("Exporting pathway enrichment...")
        for ct, df in pathway_results["gsea"].items():
            df.to_csv(out / f"pathway_enrichment_{_safe(ct)}.csv", index=False)
        if pathway_results.get("activity") is not None:
            pathway_results["activity"].to_csv(out / "pathway_activity_scores.csv")
        print(f"  ✓ {len(pathway_results['gsea'])} pathway CSVs")

    if lr_results:
        print("Exporting L-R interactions...")
        if "all" in lr_results and not lr_results["all"].empty:
            lr_results["all"].to_csv(out / "lr_interactions.csv", index=False)
        if ("disease_specific" in lr_results
                and not lr_results["disease_specific"].empty):
            lr_results["disease_specific"].to_csv(out / "lr_disease_specific.csv", index=False)
        print("  ✓ L-R CSVs")

    if genetic_results:
        print("Exporting genetic evidence...")
        for key, df in genetic_results.items():
            if isinstance(df, pd.DataFrame) and not df.empty:
                df.to_csv(out / f"genetic_{key}.csv", index=False)
        print("  ✓ genetic CSVs")

    if scores_df is not None and not scores_df.empty:
        print("Exporting ranked targets...")
        scores_df.to_csv(out / "ranked_targets.csv", index=False)
        try:
            from target_scoring import generate_target_cards
            cards = generate_target_cards(scores_df, ot_annotations=ot_annotations)
            (out / "target_evidence_cards.json").write_text(
                json.dumps(cards, indent=2, default=str)
            )
            print(f"  ✓ ranked_targets.csv ({scores_df.shape[0]} rows) + cards JSON")
        except Exception as exc:
            print(f"  warning: target cards export failed: {exc}")

    print("Writing analysis_manifest.json...")
    manifest = {
        "timestamp": datetime.utcnow().isoformat() + "Z",
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "n_celltypes": int(adata.obs["cell_type"].nunique()
                            if "cell_type" in adata.obs.columns else 0),
        "n_conditions": int(adata.obs["condition"].nunique()
                             if "condition" in adata.obs.columns else 0),
        "outputs": [str(p.relative_to(out)) for p in out.glob("*.csv")],
    }
    if scores_df is not None and not scores_df.empty:
        tier_counts = scores_df["priority"].value_counts().to_dict()
        manifest["target_summary"] = {
            "n_total": int(scores_df.shape[0]),
            "n_high": int(tier_counts.get("HIGH", 0)),
            "n_medium": int(tier_counts.get("MEDIUM", 0)),
            "n_low": int(tier_counts.get("LOW", 0)),
        }
    (out / "analysis_manifest.json").write_text(json.dumps(manifest, indent=2, default=str))
    print(f"  ✓ {out / 'analysis_manifest.json'}")

    print("\n=== Export Complete ===")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, help=".h5ad input")
    parser.add_argument("--scores", default=None, help="ranked_targets.csv")
    parser.add_argument("--output-dir", default="results")
    args = parser.parse_args()

    import scanpy as sc
    adata = sc.read_h5ad(args.input)
    scores_df = pd.read_csv(args.scores) if args.scores else None
    export_all(adata, scores_df=scores_df, output_dir=args.output_dir)


if __name__ == "__main__":
    main()
