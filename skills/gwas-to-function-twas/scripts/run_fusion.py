#!/usr/bin/env python3
"""Run FUSION TWAS across tissues and chromosomes.

This is a wrapper over the ``FUSION.assoc_test.R`` script. It expects FUSION's
PLINK-compatible per-tissue weight directories (``GTEx.<tissue>.pos`` plus per-
chromosome ``.RDat`` files) and a 1000 Genomes-style LD reference. Outputs are
collected per tissue and concatenated into a single TSV with a ``TISSUE`` tag.

Example:
    python scripts/run_fusion.py \\
        --gwas gwas_harmonized.txt \\
        --weights weights/GTEx_v8/ \\
        --tissues selected_tissues.txt \\
        --ref-ld-panel LDREF/ \\
        --output-dir results/fusion/
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas")


def run_fusion(
    gwas: Path | str,
    weights_dir: Path,
    tissues: list[str],
    ref_ld_panel: Path,
    output_dir: Path,
    *,
    models: list[str] | None = None,
    chr_range: range = range(1, 23),
    fusion_script: str = "FUSION.assoc_test.R",
) -> pd.DataFrame:
    """Run FUSION per tissue per chromosome and concatenate the results.

    ``gwas`` may be a path or a DataFrame; if a DataFrame, it is written to a
    temporary file first.
    """
    if models is None:
        models = ["top1", "enet", "lasso", "bslmm"]
    output_dir.mkdir(parents=True, exist_ok=True)

    if isinstance(gwas, pd.DataFrame):
        tmp = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
        gwas.to_csv(tmp.name, sep="\t", index=False)
        gwas_path = Path(tmp.name)
    else:
        gwas_path = Path(gwas)

    frames: list[pd.DataFrame] = []
    for tissue in tissues:
        pos_file = weights_dir / f"GTEx.{tissue}.pos"
        if not pos_file.exists():
            print(f"  [{tissue}] ✖ no .pos file at {pos_file} — skipping")
            continue

        tissue_frames: list[pd.DataFrame] = []
        for chrom in chr_range:
            out_prefix = output_dir / f"{tissue}_chr{chrom}"
            cmd = [
                "Rscript", fusion_script,
                "--sumstats", str(gwas_path),
                "--weights",  str(pos_file),
                "--weights_dir", str(weights_dir),
                "--ref_ld_chr",  str(ref_ld_panel / "1000G.EUR."),
                "--chr", str(chrom),
                "--out", str(out_prefix),
            ]
            for model in models:
                if model != "top1":
                    cmd += ["--models", model]
            print(f"  [{tissue} chr{chrom}] {' '.join(cmd)}")
            try:
                subprocess.run(cmd, check=True, capture_output=True, text=True)
            except FileNotFoundError:
                raise RuntimeError(
                    "Rscript or FUSION.assoc_test.R missing — see installation-guide.md")
            except subprocess.CalledProcessError as exc:
                sys.stderr.write(exc.stderr)
                print(f"  [{tissue} chr{chrom}] ✖ FUSION failed — continuing")
                continue
            result_path = out_prefix.with_suffix(".dat")
            if result_path.exists():
                chr_df = pd.read_csv(result_path, sep="\t")
                tissue_frames.append(chr_df)

        if tissue_frames:
            tissue_df = pd.concat(tissue_frames, ignore_index=True)
            tissue_df["TISSUE"] = tissue
            frames.append(tissue_df)
            print(f"  [{tissue}] ✓ {len(tissue_df):,} gene tests")

    if not frames:
        print("✖ FUSION produced no results")
        return pd.DataFrame()

    combined = pd.concat(frames, ignore_index=True)
    out_file = output_dir / "fusion_all_tissues.txt"
    combined.to_csv(out_file, sep="\t", index=False)
    print(f"✓ FUSION combined results: {len(combined):,} rows / {out_file}")
    return combined


def filter_significant(
    results: pd.DataFrame,
    *,
    method: str = "bonferroni",
    threshold: float | None = None,
    p_column: str = "TWAS.P",
) -> pd.DataFrame:
    """Apply Bonferroni or BH-FDR multiple-testing correction."""
    if results.empty:
        return results
    if method == "bonferroni":
        cutoff = threshold if threshold is not None else 0.05 / len(results)
        sig = results.loc[results[p_column] < cutoff].copy()
        print(f"  Bonferroni p < {cutoff:.2e}: {len(sig):,} significant genes")
        return sig
    if method == "fdr":
        from scipy.stats import false_discovery_control
        results = results.copy()
        results["FDR"] = false_discovery_control(results[p_column])
        sig = results.loc[results["FDR"] < 0.05].copy()
        print(f"  FDR < 0.05: {len(sig):,} significant genes")
        return sig
    raise ValueError(f"unknown method '{method}'")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--gwas", required=True)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--tissues", type=Path, required=True)
    parser.add_argument("--ref-ld-panel", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--models", nargs="+",
                        default=["top1", "enet", "lasso", "bslmm"])
    parser.add_argument("--correction", choices=["bonferroni", "fdr"],
                        default="bonferroni")
    args = parser.parse_args()

    tissues = [t.strip() for t in args.tissues.read_text().splitlines()
               if t.strip()]
    print(f"=== FUSION TWAS across {len(tissues)} tissue(s) ===")
    df = run_fusion(args.gwas, args.weights, tissues, args.ref_ld_panel,
                    args.output_dir, models=args.models)
    if df.empty:
        sys.exit(1)
    sig = filter_significant(df, method=args.correction)
    sig.to_csv(args.output_dir / "fusion_significant.txt",
               sep="\t", index=False)
    print(f"✓ FUSION completed: {len(df):,} rows total / "
          f"{len(sig):,} significant")


if __name__ == "__main__":
    main()
