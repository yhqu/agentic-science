#!/usr/bin/env python3
"""Compute hit counts at a sweep of padj and log2FC thresholds.

Useful for visualizing how the choice of cutoff changes the size of the
significant-gene list. Produces a small CSV grid that you can paste into
a methods section to justify the cutoff actually chosen.

Inputs:
    --input PATH     A DE results table (standardized or raw).
    --padj-grid LIST Comma-separated padj cutoffs (default: 0.01,0.05,0.1).
    --lfc-grid  LIST Comma-separated |log2FC| cutoffs (default: 0,0.5,1,2).
    --output PATH    Output CSV (default: stdout).

Outputs:
    A long-format CSV with columns: padj_cutoff, lfc_cutoff, n_hits, n_up, n_down.

Example:
    python3 compute_padj_breakdown.py --input deseq_out.csv \\
        --padj-grid 0.01,0.05,0.1 --lfc-grid 0,0.5,1,2
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install pandas")

THIS_DIR = Path(__file__).parent
sys.path.insert(0, str(THIS_DIR))
from standardize_results import standardize


def _read_de(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(path, sep=sep)
    if "padj" not in df.columns:
        df = standardize(df)
    return df


def breakdown(df: pd.DataFrame,
              padj_grid: list[float],
              lfc_grid:  list[float]) -> pd.DataFrame:
    rows = []
    valid = df[df["padj"].notna()]
    for p_cut in padj_grid:
        for l_cut in lfc_grid:
            hits = valid[(valid["padj"] <= p_cut) &
                         (valid["log2FC"].abs() >= l_cut)]
            rows.append({
                "padj_cutoff": p_cut,
                "lfc_cutoff":  l_cut,
                "n_hits":      len(hits),
                "n_up":        int((hits["log2FC"] > 0).sum()),
                "n_down":      int((hits["log2FC"] < 0).sum()),
            })
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute hit-count grid across padj and log2FC cutoffs."
    )
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--padj-grid", default="0.01,0.05,0.1",
                        help="Comma-separated padj cutoffs")
    parser.add_argument("--lfc-grid", default="0,0.5,1,2",
                        help="Comma-separated |log2FC| cutoffs")
    parser.add_argument("--output", type=Path, default=None,
                        help="Output CSV (default: stdout)")
    args = parser.parse_args()

    padj_grid = [float(x) for x in args.padj_grid.split(",")]
    lfc_grid  = [float(x) for x in args.lfc_grid.split(",")]

    df  = _read_de(args.input)
    out = breakdown(df, padj_grid, lfc_grid)

    if args.output is None:
        out.to_csv(sys.stdout, index=False)
    else:
        out.to_csv(args.output, index=False)
        print(f"✓ wrote breakdown grid to {args.output}: "
              f"{len(out)} cutoff combinations", file=sys.stderr)


if __name__ == "__main__":
    main()
