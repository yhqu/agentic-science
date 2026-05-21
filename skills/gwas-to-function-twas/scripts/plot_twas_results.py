#!/usr/bin/env python3
"""Manhattan and QQ plots for TWAS results, plus a per-locus association plot.

Reads a TWAS results table (S-PrediXcan or FUSION schema), writes:
  - manhattan.<ext>      gene-wise Manhattan over CHR/BP
  - qq.<ext>             observed vs expected log10(p)
  - locus_<gene>.<ext>   per-gene zoom plot, with GWAS markers if --gwas given

Example:
    python scripts/plot_twas_results.py \\
        --twas-results results/spredixxcan/Artery_Coronary.csv \\
        --gwas gwas_harmonized.txt \\
        --output-dir figures/
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit("Install required packages with: pip install pandas numpy matplotlib")


def _detect_p_column(df: pd.DataFrame) -> str:
    for c in ("PVALUE", "pvalue", "TWAS.P", "P", "pval"):
        if c in df.columns:
            return c
    raise ValueError(f"could not find a p-value column in {list(df.columns)}")


def _save_both(fig, base: Path) -> None:
    base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(base.with_suffix(".svg"),          bbox_inches="tight")
    plt.close(fig)
    print(f"    -> {base.with_suffix('.png')}")
    print(f"    -> {base.with_suffix('.svg')}")


def manhattan(df: pd.DataFrame, p_col: str, output: Path) -> None:
    df = df.dropna(subset=[p_col]).copy()
    df["log10p"] = -np.log10(df[p_col].clip(lower=1e-300))
    df = df.sort_values(["CHR", "BP"]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(12, 5))
    offset = 0
    ticks, labels = [], []
    for chrom, group in df.groupby("CHR"):
        ax.scatter(group["BP"] + offset, group["log10p"], s=10,
                   c="#3a7ca5" if chrom % 2 == 0 else "#2c3e50",
                   alpha=0.7, edgecolors="none")
        ticks.append(offset + group["BP"].max() / 2)
        labels.append(str(chrom))
        offset += group["BP"].max() + 1e5
    threshold = -np.log10(0.05 / len(df))
    ax.axhline(threshold, color="#c0392b", lw=1.2, linestyle="--",
               label=f"Bonferroni (p = 0.05/{len(df)})")
    ax.set_xticks(ticks); ax.set_xticklabels(labels, fontsize=9)
    ax.set_xlabel("Chromosome"); ax.set_ylabel("-log10(p)")
    ax.set_title("TWAS Manhattan plot")
    ax.legend(loc="upper right", fontsize=8)
    _save_both(fig, output / "manhattan")


def qq_plot(df: pd.DataFrame, p_col: str, output: Path) -> None:
    pvals = df[p_col].dropna().sort_values().values
    n = len(pvals)
    expected = -np.log10(np.linspace(1.0 / n, 1.0, n))
    observed = -np.log10(np.clip(pvals, 1e-300, 1.0))
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(expected[::-1], observed, s=8, color="#3a7ca5", alpha=0.6,
               edgecolors="none")
    lim = max(expected.max(), observed.max()) + 0.5
    ax.plot([0, lim], [0, lim], "--", color="#c0392b", lw=1.2)
    ax.set_xlim(0, lim); ax.set_ylim(0, lim)
    ax.set_xlabel("Expected -log10(p)"); ax.set_ylabel("Observed -log10(p)")
    ax.set_title("TWAS QQ plot")
    _save_both(fig, output / "qq")


def locus_plot(
    df: pd.DataFrame, gene_col: str, p_col: str,
    gene: str, gwas: pd.DataFrame | None,
    output: Path,
) -> None:
    row = df.loc[df[gene_col] == gene]
    if row.empty:
        print(f"  locus plot: gene '{gene}' not in TWAS results")
        return
    row = row.iloc[0]
    chrom, bp = int(row["CHR"]), int(row.get("BP", row.get("P0", 0)))
    p = float(row[p_col])

    fig, ax = plt.subplots(figsize=(8, 5))
    if gwas is not None:
        w = 500_000
        win = gwas[(gwas["CHR"] == chrom) &
                   (gwas["BP"].between(bp - w, bp + w))]
        ax.scatter(win["BP"], -np.log10(win["P"].clip(lower=1e-300)),
                   s=12, alpha=0.5, color="#7f8c8d", label="GWAS SNPs")
    ax.scatter([bp], [-np.log10(max(p, 1e-300))], s=200, color="#c0392b",
               marker="*", label=f"{gene} (TWAS)")
    ax.set_xlabel(f"chr{chrom} position (bp)"); ax.set_ylabel("-log10(p)")
    ax.set_title(f"Locus zoom around {gene}")
    ax.legend(loc="upper right", fontsize=8)
    _save_both(fig, output / f"locus_{gene}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--twas-results", type=Path, required=True)
    parser.add_argument("--gwas", type=Path, default=None)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--locus-genes", nargs="*", default=[],
                        help="Gene symbols to draw per-locus zoom plots for")
    args = parser.parse_args()

    print("=== TWAS plots ===")
    df = pd.read_csv(args.twas_results, sep=None, engine="python")
    p_col = _detect_p_column(df)
    gene_col = "GENE" if "GENE" in df.columns else df.columns[0]

    manhattan(df, p_col, args.output_dir)
    qq_plot(df, p_col, args.output_dir)

    if args.locus_genes:
        gwas_df = pd.read_csv(args.gwas, sep="\t") if args.gwas else None
        for g in args.locus_genes:
            locus_plot(df, gene_col, p_col, g, gwas_df, args.output_dir)

    print(f"✓ TWAS plots completed: {len(df):,} rows / {args.output_dir}")


if __name__ == "__main__":
    main()
