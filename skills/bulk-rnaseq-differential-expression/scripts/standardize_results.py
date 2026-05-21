#!/usr/bin/env python3
"""Standardize a DE results table to a common schema.

Detects the tool that produced the table (DESeq2, edgeR, or limma) by its
column names and renames to (gene_id, log2FC, pvalue, padj, baseMean).
Optionally filters by padj + |log2FC| in the same call.

Inputs (CLI):
    --input PATH       CSV/TSV with a header row and gene IDs in either the
                       first column or the index.
    --gene-col NAME    Optional explicit gene-ID column; default tries
                       common names and finally falls back to the index.
    --output PATH      Output CSV (default: stdout).
    --padj-cutoff X    Optional; if set, filter to rows with padj <= X.
    --lfc-cutoff X     Optional; if set, filter to rows with |log2FC| >= X.

Outputs:
    A CSV with columns: gene_id, log2FC, pvalue, padj, baseMean, source_tool.

Example:
    python3 standardize_results.py --input deseq_out.csv \\
        --padj-cutoff 0.05 --lfc-cutoff 1 --output filtered.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install pandas")


_TOOL_SIGNATURES = {
    "DESeq2": {"log2FoldChange", "padj"},
    "edgeR":  {"logFC", "FDR"},
    "limma":  {"logFC", "adj.P.Val"},
}

_RENAME_MAP = {
    "DESeq2": {
        "log2FoldChange": "log2FC",
        "pvalue":         "pvalue",
        "padj":           "padj",
        "baseMean":       "baseMean",
    },
    "edgeR": {
        "logFC":  "log2FC",
        "PValue": "pvalue",
        "FDR":    "padj",
        "logCPM": "baseMean",
    },
    "limma": {
        "logFC":     "log2FC",
        "P.Value":   "pvalue",
        "adj.P.Val": "padj",
        "AveExpr":   "baseMean",
    },
}


def detect_tool(columns: set[str]) -> str:
    """Return the most likely producing tool given a column-set."""
    for tool, signature in _TOOL_SIGNATURES.items():
        if signature.issubset(columns):
            return tool
    raise ValueError(
        "Could not identify the DE tool from columns. Expected one of:\n"
        + "\n".join(f"  {t}: contains {sorted(s)}" for t, s in _TOOL_SIGNATURES.items())
        + f"\n  Got: {sorted(columns)}"
    )


def standardize(df: pd.DataFrame, gene_col: str | None = None) -> pd.DataFrame:
    """Rename columns to the common schema and add a `source_tool` column."""
    tool   = detect_tool(set(df.columns))
    rename = _RENAME_MAP[tool]

    if gene_col is None:
        for candidate in ("gene_id", "gene", "GeneID", "ID", "Geneid"):
            if candidate in df.columns:
                gene_col = candidate
                break

    out = df.rename(columns=rename).copy()
    if gene_col is not None and gene_col in df.columns:
        out["gene_id"] = df[gene_col]
    elif df.index.name is not None or not isinstance(df.index, pd.RangeIndex):
        out["gene_id"] = df.index.astype(str)
    else:
        raise ValueError("No gene_id column found and index is unnamed integer range")

    out["source_tool"] = tool
    keep = ["gene_id", "log2FC", "pvalue", "padj", "baseMean", "source_tool"]
    return out[[c for c in keep if c in out.columns]]


def apply_filter(df: pd.DataFrame,
                 padj_cutoff: float | None,
                 lfc_cutoff:  float | None) -> pd.DataFrame:
    """Filter by padj <= cutoff and |log2FC| >= cutoff (both optional)."""
    out = df.copy()
    if padj_cutoff is not None:
        out = out[out["padj"].notna() & (out["padj"] <= padj_cutoff)]
    if lfc_cutoff is not None:
        out = out[out["log2FC"].abs() >= lfc_cutoff]
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Standardize a DE results table to a common schema."
    )
    parser.add_argument("--input", required=True, type=Path,
                        help="Input CSV/TSV with DE results.")
    parser.add_argument("--gene-col", default=None,
                        help="Column containing gene IDs (optional).")
    parser.add_argument("--output", type=Path, default=None,
                        help="Output CSV path (default: stdout).")
    parser.add_argument("--padj-cutoff", type=float, default=None,
                        help="If set, retain rows with padj <= cutoff.")
    parser.add_argument("--lfc-cutoff", type=float, default=None,
                        help="If set, retain rows with |log2FC| >= cutoff.")
    args = parser.parse_args()

    sep = "\t" if args.input.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(args.input, sep=sep)
    std = standardize(df, gene_col=args.gene_col)
    print(f"detected source tool: {std['source_tool'].iloc[0]}", file=sys.stderr)
    print(f"total rows: {len(std)}", file=sys.stderr)

    filtered = apply_filter(std, args.padj_cutoff, args.lfc_cutoff)
    if (args.padj_cutoff is not None) or (args.lfc_cutoff is not None):
        print(f"after filter: {len(filtered)} rows", file=sys.stderr)
        if "log2FC" in filtered.columns:
            n_up   = int((filtered["log2FC"] > 0).sum())
            n_down = int((filtered["log2FC"] < 0).sum())
            print(f"   up={n_up}  down={n_down}", file=sys.stderr)

    if args.output is None:
        filtered.to_csv(sys.stdout, index=False)
    else:
        filtered.to_csv(args.output, index=False)
        print(f"✓ wrote {args.output}: {len(filtered)} rows", file=sys.stderr)


if __name__ == "__main__":
    main()
