"""Pseudobulk differential expression per cell type with DESeq2 → Wilcoxon fallback.

Inputs:  AnnData with raw counts (`layers['counts']`), `cell_type`, `condition`, `sample_id`.
Outputs: dict of `{cell_type: DataFrame}` with DE results; per-cell-type CSVs written incrementally.
Example:
    python pseudobulk_de.py --input adata.h5ad --output-dir results \\
        --reference Healthy --condition-key condition --sample-key sample_id
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, TYPE_CHECKING

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install numpy pandas")

if TYPE_CHECKING:
    from anndata import AnnData


def _save_de_incremental(df: pd.DataFrame, celltype: str, output_dir: Optional[str]) -> None:
    """Write a per-cell-type DE CSV immediately for crash resilience."""
    if not output_dir:
        return
    safe = celltype.replace("/", "_").replace(" ", "_")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / f"de_results_{safe}.csv", index=False)
    print(f"  ✓ {out / f'de_results_{safe}.csv'} ({df.shape[0]} rows)")


def _aggregate_pseudobulk(
    adata: "AnnData",
    celltype: str,
    celltype_key: str,
    sample_key: str,
    condition_key: str,
    layer: str,
    min_cells: int,
) -> tuple:
    meta = adata.obs
    cells = meta.index[meta[celltype_key].astype(str) == celltype]
    if len(cells) == 0:
        return None, None
    sub_obs = meta.loc[cells]
    samples = sub_obs[sample_key].unique()
    rows = []
    sample_meta_rows = []
    counts_layer = adata.layers[layer] if layer else adata.X
    for s in samples:
        idx = sub_obs.index[sub_obs[sample_key] == s]
        if len(idx) < min_cells:
            continue
        positions = adata.obs_names.get_indexer(idx)
        sub_counts = counts_layer[positions, :]
        if hasattr(sub_counts, "toarray"):
            sub_counts = sub_counts.toarray()
        sum_row = np.asarray(sub_counts.sum(axis=0)).ravel()
        rows.append(sum_row)
        cond_val = adata.obs.loc[idx, condition_key].iloc[0]
        sample_meta_rows.append({
            "sample": s,
            condition_key: str(cond_val),
            "n_cells": int(len(idx)),
        })
    if not rows:
        return None, None
    counts_df = pd.DataFrame(np.vstack(rows),
                              columns=adata.var_names,
                              index=[m["sample"] for m in sample_meta_rows])
    meta_df = pd.DataFrame(sample_meta_rows).set_index("sample")
    return counts_df, meta_df


def _run_deseq2(counts_df: pd.DataFrame, meta_df: pd.DataFrame,
                  condition_key: str, reference: str) -> Optional[pd.DataFrame]:
    try:
        from pydeseq2.dds import DeseqDataSet
        from pydeseq2.ds import DeseqStats
    except ImportError:
        return None

    meta_df = meta_df.copy()
    meta_df[condition_key] = pd.Categorical(meta_df[condition_key],
                                              categories=sorted(meta_df[condition_key].unique()),
                                              ordered=False)
    try:
        counts_int = counts_df.round().astype("int64").T  # samples × genes for pydeseq2
        dds = DeseqDataSet(
            counts=counts_int.T.astype("int64"),
            metadata=meta_df,
            design_factors=[condition_key],
        )
        dds.deseq2()
        levels = meta_df[condition_key].cat.categories.tolist()
        non_ref = [l for l in levels if l != reference]
        if not non_ref:
            return None
        stats = DeseqStats(dds, contrast=[condition_key, non_ref[0], reference])
        stats.summary()
        df = stats.results_df.copy()
        df["gene"] = df.index
        df["n_samples"] = int(meta_df.shape[0])
        df["test"] = "DESeq2"
        df = df.reset_index(drop=True)
        if df["padj"].notna().sum() == 0 or (df["padj"].fillna(1) >= 0.999).all():
            return None
        return df
    except Exception as exc:
        print(f"    DESeq2 failed: {exc}")
        return None


def _run_wilcoxon(adata: "AnnData", celltype: str,
                   celltype_key: str, condition_key: str,
                   reference: str) -> pd.DataFrame:
    """Cell-level Wilcoxon fallback (exploratory only)."""
    try:
        import scanpy as sc
    except ImportError:
        sys.exit("Install with: pip install scanpy")
    sub = adata[adata.obs[celltype_key].astype(str) == celltype].copy()
    if sub.obs[condition_key].nunique() < 2:
        return pd.DataFrame()
    sc.tl.rank_genes_groups(
        sub, groupby=condition_key, method="wilcoxon", reference=reference
    )
    rec = sub.uns["rank_genes_groups"]
    other = [c for c in rec["names"].dtype.names if c != reference][0]
    df = pd.DataFrame({
        "gene": rec["names"][other],
        "log2FoldChange": rec["logfoldchanges"][other],
        "pvalue": rec["pvals"][other],
        "padj": rec["pvals_adj"][other],
        "baseMean": 1.0,
        "n_samples": int(sub.obs["sample_id"].nunique()
                          if "sample_id" in sub.obs.columns else sub.n_obs),
        "test": "Wilcoxon",
    })
    return df


def run_pseudobulk_de(
    adata: "AnnData",
    condition_key: str = "condition",
    sample_key: str = "sample_id",
    celltype_key: str = "cell_type",
    reference: str = "Healthy",
    layer: str = "counts",
    min_cells: int = 10,
    min_samples: int = 2,
    output_dir: Optional[str] = "results",
) -> Dict[str, pd.DataFrame]:
    """Run pseudobulk DE per cell type. Returns `{cell_type: DataFrame}`."""
    if layer and layer not in adata.layers:
        print(f"  warning: layer `{layer}` missing — using adata.X (must be raw counts)")
        layer = None
    if condition_key not in adata.obs.columns:
        raise KeyError(f"`{condition_key}` not in adata.obs")
    if reference not in adata.obs[condition_key].astype(str).unique():
        raise ValueError(
            f"reference `{reference}` not in conditions: "
            f"{sorted(adata.obs[condition_key].astype(str).unique())}"
        )

    cell_types = sorted(adata.obs[celltype_key].astype(str).unique())
    print(f"Running pseudobulk DE on {len(cell_types)} cell types...")
    out: Dict[str, pd.DataFrame] = {}
    for ct in cell_types:
        print(f"-- {ct} --")
        counts_df, meta_df = _aggregate_pseudobulk(
            adata, ct, celltype_key, sample_key, condition_key,
            layer if layer else "X", min_cells,
        )
        if counts_df is None:
            print(f"  skipping (no samples with ≥ {min_cells} cells)")
            continue
        per_cond = meta_df[condition_key].value_counts()
        if (per_cond < min_samples).any():
            print(f"  pseudobulk too small ({per_cond.to_dict()}); using Wilcoxon fallback")
            df = _run_wilcoxon(adata, ct, celltype_key, condition_key, reference)
            if df.empty:
                continue
        else:
            df = _run_deseq2(counts_df, meta_df, condition_key, reference)
            if df is None:
                print("  DESeq2 fell over; using Wilcoxon fallback")
                df = _run_wilcoxon(adata, ct, celltype_key, condition_key, reference)
            df["n_samples"] = int(meta_df.shape[0])
        if df is None or df.empty:
            continue
        df["cell_type"] = ct
        out[ct] = df
        _save_de_incremental(df, ct, output_dir)

    if output_dir:
        summary_rows = []
        for ct, df in out.items():
            sig = (df["padj"] < 0.05) & (df["log2FoldChange"].abs() > 0.25)
            summary_rows.append({
                "cell_type": ct,
                "n_significant": int(sig.sum()),
                "n_up": int(((df["log2FoldChange"] > 0) & sig).sum()),
                "n_down": int(((df["log2FoldChange"] < 0) & sig).sum()),
                "n_samples": int(df["n_samples"].iloc[0]),
                "test": str(df["test"].iloc[0]),
            })
        Path(output_dir).mkdir(parents=True, exist_ok=True)
        pd.DataFrame(summary_rows).to_csv(Path(output_dir) / "de_summary.csv", index=False)
        print(f"  ✓ {Path(output_dir) / 'de_summary.csv'}")

    print(f"✓ Pseudobulk DE complete: {len(out)} cell types with results")
    return out


def run_cell_level_de(
    adata: "AnnData",
    condition_key: str = "condition",
    celltype_key: str = "cell_type",
    reference: str = "Healthy",
) -> Dict[str, pd.DataFrame]:
    """Cell-level Wilcoxon for every cell type (exploratory only)."""
    out: Dict[str, pd.DataFrame] = {}
    for ct in sorted(adata.obs[celltype_key].astype(str).unique()):
        df = _run_wilcoxon(adata, ct, celltype_key, condition_key, reference)
        if not df.empty:
            df["cell_type"] = ct
            out[ct] = df
    return out


def get_disease_signature_genes(
    de_results: Dict[str, pd.DataFrame],
    padj_threshold: float = 0.05,
    log2fc_threshold: float = 0.25,
) -> Dict[str, List[str]]:
    """Pull significant DEGs per cell type."""
    out: Dict[str, List[str]] = {}
    for ct, df in de_results.items():
        mask = (df["padj"] < padj_threshold) & (df["log2FoldChange"].abs() > log2fc_threshold)
        out[ct] = df.loc[mask, "gene"].tolist()
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, help=".h5ad input")
    parser.add_argument("--output-dir", default="results")
    parser.add_argument("--condition-key", default="condition")
    parser.add_argument("--sample-key", default="sample_id")
    parser.add_argument("--celltype-key", default="cell_type")
    parser.add_argument("--reference", required=True)
    parser.add_argument("--layer", default="counts")
    parser.add_argument("--min-cells", type=int, default=10)
    parser.add_argument("--min-samples", type=int, default=2)
    args = parser.parse_args()

    import scanpy as sc
    adata = sc.read_h5ad(args.input)
    run_pseudobulk_de(
        adata,
        condition_key=args.condition_key,
        sample_key=args.sample_key,
        celltype_key=args.celltype_key,
        reference=args.reference,
        layer=args.layer,
        min_cells=args.min_cells,
        min_samples=args.min_samples,
        output_dir=args.output_dir,
    )


if __name__ == "__main__":
    main()
