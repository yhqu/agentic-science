"""Load and standardize differential-expression results.

Accepts DESeq2, edgeR, and limma column naming conventions. Splits into
up / down / background sets and returns a dict in the shape the
integration workflow expects.

Example:
    python load_de_results.py --in de.csv --padj-thr 0.05 --log2fc-thr 1.0
"""

from __future__ import annotations

import argparse
import os
import sys
from typing import Optional

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install pandas numpy")


_GENE_COLS = [
    "gene", "Gene", "GENE",
    "gene_name", "gene_symbol", "symbol",
    "GeneName", "GeneSymbol", "Symbol",
    "id", "ID", "gene_id",
]
_LOG2FC_COLS = ["log2FoldChange", "logFC", "log2FC", "lfc", "Log2FC"]
_PADJ_COLS = ["padj", "FDR", "adj.P.Val", "p_adjusted", "qvalue", "q_value", "p.adjust"]


def _detect(df, candidates):
    for name in candidates:
        if name in df.columns:
            return name
    return None


def load_de_results(
    file_path: str,
    gene_col: Optional[str] = None,
    log2fc_col: Optional[str] = None,
    padj_col: Optional[str] = None,
    padj_threshold: float = 0.05,
    log2fc_threshold: float = 1.0,
) -> dict:
    """Return a dict with `de_all`, `de_up`, `de_down`, `background_genes`, counts."""
    if not os.path.exists(file_path):
        raise FileNotFoundError(file_path)

    sep = "\t" if file_path.lower().endswith((".tsv", ".tab")) else ","
    df = pd.read_csv(file_path, sep=sep)

    if gene_col is None and _detect(df, _GENE_COLS) is None:
        if not pd.api.types.is_numeric_dtype(df.index):
            df = df.reset_index().rename(columns={df.columns[0]: "gene"})

    gene_col   = gene_col   or _detect(df, _GENE_COLS) or df.columns[0]
    log2fc_col = log2fc_col or _detect(df, _LOG2FC_COLS)
    padj_col   = padj_col   or _detect(df, _PADJ_COLS)

    if log2fc_col is None:
        raise ValueError(f"No log2FC column detected. Columns: {list(df.columns)}")
    if padj_col is None:
        raise ValueError(f"No adjusted p-value column detected. Columns: {list(df.columns)}")

    print(f"  detected columns: gene={gene_col!r} log2FC={log2fc_col!r} padj={padj_col!r}")

    de_all = pd.DataFrame({
        "gene": df[gene_col].astype(str),
        "log2FoldChange": pd.to_numeric(df[log2fc_col], errors="coerce"),
        "padj": pd.to_numeric(df[padj_col], errors="coerce"),
    })
    for extra in ("baseMean", "stat", "pvalue"):
        for cand in (extra, extra.lower(), extra.upper()):
            if cand in df.columns:
                de_all[extra] = pd.to_numeric(df[cand], errors="coerce")
                break

    de_all = de_all.dropna(subset=["gene", "padj"])
    de_all = de_all[de_all["gene"] != "nan"].reset_index(drop=True)

    sig_mask  = (de_all["padj"] < padj_threshold) & (de_all["log2FoldChange"].abs() > log2fc_threshold)
    up_mask   = sig_mask & (de_all["log2FoldChange"] > 0)
    down_mask = sig_mask & (de_all["log2FoldChange"] < 0)

    out = {
        "de_all": de_all,
        "de_up": de_all.loc[up_mask, "gene"].tolist(),
        "de_down": de_all.loc[down_mask, "gene"].tolist(),
        "de_significant": de_all.loc[sig_mask, "gene"].tolist(),
        "background_genes": de_all["gene"].tolist(),
        "n_total": int(len(de_all)),
        "n_up": int(up_mask.sum()),
        "n_down": int(down_mask.sum()),
        "thresholds": {
            "padj_threshold": padj_threshold,
            "log2fc_threshold": log2fc_threshold,
        },
    }
    print(
        f"✓ Data loaded successfully: {out['n_total']} total genes, "
        f"{len(out['de_significant'])} DE genes ({out['n_up']} up, {out['n_down']} down)"
    )
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--in", dest="in_path", required=True)
    parser.add_argument("--padj-thr", type=float, default=0.05)
    parser.add_argument("--log2fc-thr", type=float, default=1.0)
    parser.add_argument("--gene-col", default=None)
    parser.add_argument("--log2fc-col", default=None)
    parser.add_argument("--padj-col", default=None)
    args = parser.parse_args()
    load_de_results(
        args.in_path,
        gene_col=args.gene_col, log2fc_col=args.log2fc_col, padj_col=args.padj_col,
        padj_threshold=args.padj_thr, log2fc_threshold=args.log2fc_thr,
    )


if __name__ == "__main__":
    main()
