"""Pre-ranked GSEA via gseapy.

Inputs:
    --input PATH          CSV with at least two columns: gene id and ranking score.
    --gene-col COL        Name of the gene-id column (default 'gene').
    --score-col COL       Name of the ranking score column (default 'log2FoldChange').
    --gene-sets NAME      gseapy library name or path to a GMT.
                          (e.g. 'KEGG_2021_Human', 'MSigDB_Hallmark_2020')
    --output-dir DIR      Output directory.
    --min-size INT        Minimum gene-set size (default 15).
    --max-size INT        Maximum gene-set size (default 500).
    --permutations INT    Number of permutations (default 1000).
    --seed INT            Random seed (default 42).

Outputs:
    <output_dir>/gsea_report.csv     Full result table (NES, FDR, leading-edge genes).
    <output_dir>/<set>.png           Enrichment plots for top sets.

Example:
    python run_gsea.py --input de.csv --gene-col gene_symbol \
        --score-col log2FoldChange --gene-sets MSigDB_Hallmark_2020 \
        --output-dir out/
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import pandas as pd
    import numpy as np
except ImportError:
    sys.exit("Install pandas and numpy with: pip install pandas numpy")

try:
    import gseapy as gp
except ImportError:
    sys.exit("Install gseapy with: pip install gseapy")


def load_ranked_list(
    path: str | Path,
    gene_col: str = "gene",
    score_col: str = "log2FoldChange",
) -> pd.Series:
    """Load a CSV/TSV and return a Series of scores indexed by gene, sorted descending.

    Genes with NA scores or duplicated names are dropped (first kept).
    """
    p = Path(path)
    ext = p.suffix.lower()
    if ext in (".csv", ".txt"):
        df = pd.read_csv(p)
    elif ext == ".tsv":
        df = pd.read_csv(p, sep="\t")
    elif ext == ".parquet":
        df = pd.read_parquet(p)
    else:
        raise ValueError(f"Unsupported extension: {ext}")

    if gene_col not in df.columns or score_col not in df.columns:
        sys.exit(f"Missing required columns: gene='{gene_col}', score='{score_col}'")

    df = df[[gene_col, score_col]].dropna()
    df = df.drop_duplicates(subset=gene_col, keep="first")
    ranked = df.set_index(gene_col)[score_col].astype(float)
    ranked = ranked.sort_values(ascending=False)
    print(f"✓ Ranked list loaded: {len(ranked)} genes (score = {score_col})")
    return ranked


def run_prerank_gsea(
    ranked: pd.Series,
    gene_sets: str | list[str] | dict,
    output_dir: str | Path,
    min_size: int = 15,
    max_size: int = 500,
    permutations: int = 1000,
    seed: int = 42,
) -> pd.DataFrame:
    """Run gseapy prerank GSEA and return the result table."""
    np.random.seed(seed)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    pre = gp.prerank(
        rnk=ranked,
        gene_sets=gene_sets,
        outdir=str(out),
        min_size=min_size,
        max_size=max_size,
        permutation_num=permutations,
        seed=seed,
        verbose=True,
    )
    report = pre.res2d.copy()
    report_path = out / "gsea_report.csv"
    report.to_csv(report_path, index=False)
    n_sig = int((report["FDR q-val"] < 0.05).sum())
    print(f"✓ GSEA completed: {n_sig} significant sets / {report_path}")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description="Pre-ranked GSEA via gseapy.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--gene-col", default="gene")
    parser.add_argument("--score-col", default="log2FoldChange")
    parser.add_argument(
        "--gene-sets",
        default="MSigDB_Hallmark_2020",
        help="gseapy library name or path to a GMT file.",
    )
    parser.add_argument("--output-dir", default="gsea_out")
    parser.add_argument("--min-size", type=int, default=15)
    parser.add_argument("--max-size", type=int, default=500)
    parser.add_argument("--permutations", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    ranked = load_ranked_list(args.input,
                              gene_col=args.gene_col,
                              score_col=args.score_col)
    run_prerank_gsea(
        ranked=ranked,
        gene_sets=args.gene_sets,
        output_dir=args.output_dir,
        min_size=args.min_size,
        max_size=args.max_size,
        permutations=args.permutations,
        seed=args.seed,
    )


if __name__ == "__main__":
    main()
