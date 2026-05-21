#!/usr/bin/env python3
"""Run S-MultiXcan to combine S-PrediXcan results across all GTEx tissues.

S-MultiXcan aggregates per-tissue association statistics into a single
cross-tissue p-value per gene; it is a useful orthogonal check on tissue-
specific TWAS hits.

Example:
    python scripts/run_smultixcan.py \\
        --gwas gwas_harmonized.txt \\
        --weights weights/GTEx_v8/ \\
        --output-prefix results/smultixcan/cross_tissue
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas")


def run_smultixcan(
    gwas: Path,
    weights_dir: Path,
    output_prefix: Path,
    *,
    models_name_pattern: str = "gtex_v8_mashr_(.*).db",
    snp_covariance_name: str = "gtex_v8_expression_covariance.txt.gz",
    snp_col: str = "SNP",
    ea_col: str = "A1",
    oa_col: str = "A2",
    beta_col: str = "BETA",
    p_col: str = "P",
) -> pd.DataFrame:
    """Invoke the ``metaxcan.SMulTiXcan`` CLI."""
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    output_file = output_prefix.with_suffix(".txt")
    snp_cov = weights_dir / snp_covariance_name

    cmd = [
        sys.executable, "-m", "metaxcan.SMulTiXcan",
        "--models_folder", str(weights_dir),
        "--models_name_pattern", models_name_pattern,
        "--snp_covariance", str(snp_cov),
        "--gwas_file", str(gwas),
        "--snp_column", snp_col,
        "--effect_allele_column", ea_col,
        "--non_effect_allele_column", oa_col,
        "--beta_column", beta_col,
        "--pvalue_column", p_col,
        "--output_file", str(output_file),
    ]
    print("  command:", " ".join(cmd))

    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except FileNotFoundError as exc:
        raise RuntimeError(
            "metaxcan CLI missing. pip install metaxcan") from exc
    except subprocess.CalledProcessError as exc:
        sys.stderr.write(exc.stderr)
        raise

    if not output_file.exists():
        raise RuntimeError(f"S-MultiXcan produced no output: {output_file}")
    df = pd.read_csv(output_file, sep="\t")
    return df


def filter_smultixcan(
    results: pd.DataFrame,
    *,
    bonferroni: float | None = None,
    p_column: str = "pvalue",
) -> pd.DataFrame:
    """Return only the genome-wide-significant cross-tissue hits."""
    n = len(results)
    if n == 0:
        return results
    threshold = bonferroni if bonferroni is not None else 0.05 / n
    sig = results.loc[results[p_column] < threshold].copy()
    print(f"  {len(sig):,} significant genes "
          f"(Bonferroni p < {threshold:.2e})")
    return sig


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--gwas", type=Path, required=True)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--output-prefix", type=Path, required=True)
    parser.add_argument("--bonferroni", type=float, default=None)
    args = parser.parse_args()

    print("=== S-MultiXcan cross-tissue meta-analysis ===")
    df = run_smultixcan(args.gwas, args.weights, args.output_prefix)
    if df.empty:
        sys.exit(1)

    sig = filter_smultixcan(df, bonferroni=args.bonferroni)
    sig_path = args.output_prefix.with_name(
        args.output_prefix.name + "_significant.csv")
    sig.to_csv(sig_path, index=False)
    print(f"✓ S-MultiXcan completed: {len(df):,} rows / {sig_path}")


if __name__ == "__main__":
    main()
