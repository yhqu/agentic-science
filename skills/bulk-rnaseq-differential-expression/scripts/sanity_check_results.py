#!/usr/bin/env python3
"""Sanity checks for a DE results table.

Flags the most common interpretation problems:
- Filtering on raw pvalue rather than padj.
- All-NA padj column.
- Wildly asymmetric up/down hit counts.
- Very large unshrunken log2FC values dominating the top of the list.
- Suspicious lack of any hits.

Inputs:
    --input PATH    A standardized CSV (columns gene_id, log2FC, pvalue, padj,
                    baseMean, source_tool) or a raw DE table from
                    DESeq2/edgeR/limma (the script will standardize internally).
    --padj X        padj cutoff to evaluate (default 0.05).
    --lfc  X        |log2FC| cutoff to evaluate (default 1).

Outputs:
    Prints a human-readable report to stdout. Exit code 0 if no warnings,
    1 if any sanity check produced a warning.

Example:
    python3 sanity_check_results.py --input deseq_out.csv --padj 0.05 --lfc 1
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import pandas as pd
    import numpy  as np
except ImportError:
    sys.exit("Install with: pip install pandas numpy")

THIS_DIR = Path(__file__).parent
sys.path.insert(0, str(THIS_DIR))
from standardize_results import standardize


def _read_de_table(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(path, sep=sep)
    if "padj" not in df.columns:
        df = standardize(df)
    return df


def run_checks(df: pd.DataFrame, padj_cutoff: float, lfc_cutoff: float) -> list[str]:
    """Return a list of warning strings (empty if all checks pass)."""
    warnings: list[str] = []

    if "padj" not in df.columns:
        return [
            "FATAL: no 'padj' (or 'FDR'/'adj.P.Val') column. "
            "Filtering on raw p-values is wrong."
        ]

    n_total = len(df)
    n_padj_ok = df["padj"].notna().sum()
    if n_padj_ok == 0:
        warnings.append("All padj values are NA. Either independent filtering removed everything, or the column is misnamed.")
        return warnings

    # Hit counts at the chosen cutoff.
    hits = df[(df["padj"].notna()) &
              (df["padj"] <= padj_cutoff) &
              (df["log2FC"].abs() >= lfc_cutoff)]
    n_hits = len(hits)
    n_up   = int((hits["log2FC"] > 0).sum())
    n_down = int((hits["log2FC"] < 0).sum())

    print(f"Total genes tested (with padj): {n_padj_ok}")
    print(f"Total genes in table:           {n_total}")
    print(f"Hits at padj<={padj_cutoff}, |log2FC|>={lfc_cutoff}: "
          f"{n_hits}  (up={n_up}, down={n_down})\n")

    if n_hits == 0:
        warnings.append(
            "Zero hits at the chosen cutoff. Possible causes: weak signal, "
            "wrong reference level, unmodeled batch, low power (n too small). "
            "Try padj<=0.1 to see if any signal exists."
        )

    if n_hits > 0:
        ratio = max(n_up, n_down) / max(1, min(n_up, n_down))
        if ratio > 10 and n_hits > 50:
            warnings.append(
                f"Strong up/down asymmetry ({n_up} up vs {n_down} down). "
                "Check normalization, reference-level direction, and PCA "
                "for unmodeled covariates."
            )

    # Extreme LFCs are a low-count artifact unless apeglm/ashr was used.
    extreme = df["log2FC"].abs() > 10
    n_extreme = int(extreme.sum())
    if n_extreme > 0:
        warnings.append(
            f"{n_extreme} gene(s) with |log2FC| > 10. Almost certainly a "
            "low-count artifact. Run lfcShrink() (apeglm or ashr) before "
            "ranking or plotting."
        )

    # Very low baseMean among hits suggests heavy reliance on low-count genes.
    if "baseMean" in df.columns and n_hits > 0:
        low_count = (hits["baseMean"] < 10).sum()
        if low_count / n_hits > 0.5:
            warnings.append(
                f"{low_count}/{n_hits} hits have baseMean < 10. These are "
                "low-expression genes; results may be dominated by noise."
            )

    return warnings


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run sanity checks on a DE results table."
    )
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--padj",  type=float, default=0.05,
                        help="padj cutoff for hit-count check (default 0.05)")
    parser.add_argument("--lfc",   type=float, default=1.0,
                        help="|log2FC| cutoff (default 1.0)")
    args = parser.parse_args()

    df = _read_de_table(args.input)
    print(f"reading {args.input}: {len(df)} rows, columns = {list(df.columns)}\n")

    warnings = run_checks(df, padj_cutoff=args.padj, lfc_cutoff=args.lfc)
    if not warnings:
        print(f"✓ sanity checks passed: {len(df)} rows scanned, "
              f"thresholds padj<={args.padj} |log2FC|>={args.lfc}")
        sys.exit(0)

    print("=== warnings ===")
    for i, w in enumerate(warnings, 1):
        print(f"  [{i}] {w}")
    sys.exit(1)


if __name__ == "__main__":
    main()
