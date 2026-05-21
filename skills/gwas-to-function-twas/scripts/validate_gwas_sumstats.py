#!/usr/bin/env python3
"""Validate and harmonise GWAS summary statistics for the TWAS pipeline.

Reads a tab-, comma-, or whitespace-delimited GWAS file (`.gz` OK), checks for
the required columns, removes duplicates, drops rows with invalid alleles /
p-values, optionally removes strand-ambiguous SNPs, reports the
genomic-control lambda, and writes a harmonised file with canonical column
names (``SNP, CHR, BP, A1, A2, BETA, SE, P, N``).

Example:
    python scripts/validate_gwas_sumstats.py \\
        --gwas gwas_raw.txt.gz --build GRCh37 \\
        --min-n 5000 --remove-ambiguous \\
        --output gwas_harmonized.txt
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Iterable

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas numpy")


REQUIRED_COLUMNS = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "N"]
VALID_ALLELES = {"A", "T", "C", "G"}


def _detect_sep(path: Path) -> str:
    """Return the delimiter for a possibly gzipped tab/comma/space file."""
    opener = __import__("gzip").open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        first_line = fh.readline()
    if "\t" in first_line:
        return "\t"
    if "," in first_line:
        return ","
    return None  # whitespace, let pandas infer


def _rename_synonyms(df: pd.DataFrame) -> pd.DataFrame:
    """Map common alternate column names to the canonical names."""
    synonyms = {
        "rsid": "SNP", "rs_id": "SNP", "MarkerName": "SNP",
        "chr": "CHR", "chromosome": "CHR",
        "pos": "BP", "position": "BP", "POS": "BP",
        "effect_allele": "A1", "EA": "A1", "Allele1": "A1", "ALT": "A1",
        "other_allele": "A2", "NEA": "A2", "Allele2": "A2", "REF": "A2",
        "beta": "BETA", "Effect": "BETA", "b": "BETA",
        "se": "SE", "StdErr": "SE", "stderr": "SE",
        "pval": "P", "pvalue": "P", "p_value": "P", "Pvalue": "P",
        "n": "N", "samplesize": "N", "n_samples": "N",
        "maf": "MAF", "eaf": "EAF", "freq": "EAF",
    }
    df = df.rename(columns={k: v for k, v in synonyms.items()
                            if k in df.columns and v not in df.columns})
    return df


def _compute_lambda_gc(p_values: pd.Series) -> float:
    """Genomic control lambda from p-values (chi-squared 1 df)."""
    chi2 = -2.0 * np.log(p_values.clip(lower=1e-300))
    return float(np.median(chi2) / 0.4549364)  # chi^2_1 median


def _drop_ambiguous(df: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    a1 = df["A1"].str.upper()
    a2 = df["A2"].str.upper()
    ambiguous = ((a1 == "A") & (a2 == "T")) | ((a1 == "T") & (a2 == "A")) \
        | ((a1 == "C") & (a2 == "G")) | ((a1 == "G") & (a2 == "C"))
    n = int(ambiguous.sum())
    return df.loc[~ambiguous].copy(), n


def validate_gwas(
    gwas_file: str | Path,
    *,
    required_cols: Iterable[str] = REQUIRED_COLUMNS,
    min_n: int = 5000,
    remove_ambiguous: bool = False,
) -> pd.DataFrame:
    """Read, validate, and harmonise a GWAS summary-statistics file.

    Returns the cleaned DataFrame. Raises ValueError on missing columns.
    """
    path = Path(gwas_file)
    if not path.exists():
        raise FileNotFoundError(path)

    sep = _detect_sep(path)
    print(f"  reading {path} (sep={'tab' if sep == chr(9) else sep or 'whitespace'})")
    df = pd.read_csv(path, sep=sep, compression="infer", engine="python")
    df = _rename_synonyms(df)
    print(f"  loaded {len(df):,} rows; columns: {', '.join(df.columns)}")

    missing = [c for c in required_cols if c not in df.columns]
    if missing:
        raise ValueError(
            f"missing required columns {missing}. "
            f"Available: {list(df.columns)}")

    # OR -> BETA convenience if BETA absent but OR present
    if "BETA" not in df.columns and "OR" in df.columns:
        df["BETA"] = np.log(df["OR"].astype(float))

    n_before = len(df)
    dup = df["SNP"].duplicated().sum()
    if dup:
        print(f"  dropping {dup} duplicate SNP rows")
        df = df.drop_duplicates("SNP")

    bad_alleles = (~df["A1"].str.upper().isin(VALID_ALLELES)) \
        | (~df["A2"].str.upper().isin(VALID_ALLELES))
    if bad_alleles.any():
        print(f"  dropping {int(bad_alleles.sum())} rows with non-ACGT alleles")
        df = df.loc[~bad_alleles].copy()

    bad_p = (df["P"] < 0) | (df["P"] > 1) | df["P"].isna()
    if bad_p.any():
        print(f"  dropping {int(bad_p.sum())} rows with invalid p-values")
        df = df.loc[~bad_p].copy()

    if remove_ambiguous:
        df, n_amb = _drop_ambiguous(df)
        if n_amb:
            print(f"  dropping {n_amb} strand-ambiguous (A/T, C/G) SNPs")

    if "N" in df.columns:
        median_n = float(df["N"].median())
        if median_n < min_n:
            print(f"  ⚠ median N = {median_n:.0f} below recommended {min_n}")
        else:
            print(f"  median N = {median_n:.0f}")

    extreme_b = (df["BETA"].abs() > 10).sum()
    extreme_se = (df["SE"] > 10).sum()
    if extreme_b:
        print(f"  ⚠ {extreme_b} SNPs with |BETA| > 10 — inspect for unit errors")
    if extreme_se:
        print(f"  ⚠ {extreme_se} SNPs with SE > 10 — inspect for unit errors")

    lambda_gc = _compute_lambda_gc(df["P"])
    print(f"  λGC = {lambda_gc:.3f}")
    if lambda_gc > 2.0:
        print("  ⚠ high inflation — check population stratification")
    elif lambda_gc > 1.1:
        print("  ⚠ moderate inflation — run LDSC intercept test")

    print(f"  kept {len(df):,} / {n_before:,} rows after QC")
    return df


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--gwas", required=True, help="Path to summary stats")
    parser.add_argument("--output", required=True, help="Output harmonised TSV")
    parser.add_argument("--build", choices=["GRCh37", "GRCh38"],
                        default="GRCh37", help="Declared genome build")
    parser.add_argument("--min-n", type=int, default=5000)
    parser.add_argument("--remove-ambiguous", action="store_true",
                        help="Drop A/T and C/G strand-ambiguous SNPs")
    args = parser.parse_args()

    print("=== GWAS summary-statistics QC ===")
    print(f"  declared build: {args.build}")

    df = validate_gwas(args.gwas, min_n=args.min_n,
                       remove_ambiguous=args.remove_ambiguous)

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, sep="\t", index=False)
    print(f"✓ Validation complete: {len(df):,} rows / {out_path}")


if __name__ == "__main__":
    main()
