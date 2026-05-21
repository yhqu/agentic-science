#!/usr/bin/env python3
"""Run S-PrediXcan (MetaXcan) per tissue using GTEx v8 MASHR weights.

This is a thin wrapper over the ``metaxcan.SPrediXcan`` CLI. It iterates over a
list of tissues, builds the canonical command line, captures runtime, and
writes a per-tissue CSV. The combined output schema is
``GENE, GENE_NAME, TISSUE, ZSCORE, PVALUE, ...``.

Example:
    python scripts/run_spredixxcan.py \\
        --gwas gwas_harmonized.txt \\
        --weights weights/GTEx_v8/ \\
        --tissues selected_tissues.txt \\
        --output-dir results/spredixxcan/
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas")


def _build_command(
    gwas: Path, weights_db: Path, covariance: Path, output_file: Path,
    snp_col: str, ea_col: str, oa_col: str, beta_col: str, p_col: str,
) -> list[str]:
    return [
        sys.executable, "-m", "metaxcan.SPrediXcan",
        "--model_db_path",    str(weights_db),
        "--covariance",       str(covariance),
        "--gwas_file",        str(gwas),
        "--snp_column",                snp_col,
        "--effect_allele_column",       ea_col,
        "--non_effect_allele_column",   oa_col,
        "--beta_column",              beta_col,
        "--pvalue_column",                p_col,
        "--output_file",      str(output_file),
    ]


def run_spredixxcan_single_tissue(
    gwas: Path, weights_db: Path, covariance: Path, tissue: str,
    output_prefix: Path,
    *,
    snp_col: str = "SNP", ea_col: str = "A1", oa_col: str = "A2",
    beta_col: str = "BETA", p_col: str = "P",
) -> dict[str, object]:
    """Run S-PrediXcan for one tissue and return the parsed result."""
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    output_file = output_prefix.with_suffix(".csv")

    cmd = _build_command(gwas, weights_db, covariance, output_file,
                         snp_col, ea_col, oa_col, beta_col, p_col)
    print(f"  [{tissue}] {' '.join(cmd)}")

    t0 = time.time()
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except FileNotFoundError as exc:
        raise RuntimeError(
            "metaxcan CLI not found. Install with: pip install metaxcan") from exc
    except subprocess.CalledProcessError as exc:
        sys.stderr.write(exc.stderr)
        raise

    runtime = time.time() - t0
    if not output_file.exists():
        raise RuntimeError(f"S-PrediXcan produced no output: {output_file}")

    df = pd.read_csv(output_file)
    df["TISSUE"] = tissue
    print(f"  [{tissue}] ✓ {len(df):,} gene tests in {runtime / 60:.1f} min")
    return {"results": df, "runtime": runtime, "tissue": tissue}


def run_spredixxcan_multi_tissue(
    gwas: Path, weights_dir: Path, tissues: list[str], output_dir: Path,
    *,
    weights_pattern: str = "gtex_v8_mashr_{tissue}.db",
    covariance_pattern: str = "gtex_v8_{tissue}_covariance.txt.gz",
) -> pd.DataFrame:
    """Iterate over tissues and concatenate per-tissue results."""
    output_dir.mkdir(parents=True, exist_ok=True)
    frames = []
    for tissue in tissues:
        weights_db = weights_dir / weights_pattern.format(tissue=tissue)
        covariance = weights_dir / covariance_pattern.format(tissue=tissue)
        if not weights_db.exists() or not covariance.exists():
            print(f"  [{tissue}] ✖ missing weights / covariance — skipping")
            continue
        res = run_spredixxcan_single_tissue(
            gwas, weights_db, covariance, tissue,
            output_dir / tissue,
        )
        frames.append(res["results"])

    if not frames:
        print("✖ no tissues produced results")
        return pd.DataFrame()

    combined = pd.concat(frames, ignore_index=True)
    out = output_dir / "spredixxcan_all_tissues.csv"
    combined.to_csv(out, index=False)
    print(f"✓ Combined results saved: {len(combined):,} rows / {out}")
    return combined


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--gwas", type=Path, required=True)
    parser.add_argument("--weights", type=Path, required=True,
                        help="Directory containing GTEx v8 MASHR weights and covariance")
    parser.add_argument("--tissues", type=Path, required=True,
                        help="One tissue per line, or a comma-separated list")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--snp-col", default="SNP")
    parser.add_argument("--ea-col",  default="A1")
    parser.add_argument("--oa-col",  default="A2")
    parser.add_argument("--beta-col", default="BETA")
    parser.add_argument("--p-col",    default="P")
    args = parser.parse_args()

    tissues = (args.tissues.read_text().splitlines()
               if args.tissues.exists()
               else args.tissues.name.split(","))
    tissues = [t.strip() for t in tissues if t.strip()]
    if not tissues:
        sys.exit("no tissues provided")

    print(f"=== S-PrediXcan across {len(tissues)} tissue(s) ===")
    df = run_spredixxcan_multi_tissue(
        args.gwas, args.weights, tissues, args.output_dir,
    )

    if df.empty:
        sys.exit(1)


if __name__ == "__main__":
    main()
