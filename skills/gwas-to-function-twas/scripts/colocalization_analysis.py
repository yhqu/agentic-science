#!/usr/bin/env python3
"""COLOC colocalisation analysis for TWAS-significant genes.

For each significant TWAS gene, extracts the GWAS and eQTL summary statistics
inside a ±window-kb region around the gene, hands the two summary stat sets to
the R ``coloc::coloc.abf`` routine, and reports the posterior probabilities
PP.H0–PP.H4. Genes are then filtered at the supplied PP.H4 threshold.

Example:
    python scripts/colocalization_analysis.py \\
        --twas-results results/spredixxcan/significant.txt \\
        --gwas gwas_harmonized.txt \\
        --eqtl-dir eqtl_data/GTEx_v8/ \\
        --tissue Artery_Coronary \\
        --pp4-threshold 0.8 \\
        --output-dir results/coloc/
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas")


COLOC_R_SCRIPT = r"""
suppressPackageStartupMessages(library(coloc))
args <- commandArgs(trailingOnly = TRUE)
gwas_json  <- args[1]
eqtl_json  <- args[2]
gwas_type  <- args[3]   # "cc" or "quant"
output     <- args[4]

gwas <- jsonlite::fromJSON(gwas_json)
eqtl <- jsonlite::fromJSON(eqtl_json)

gwas_list <- list(beta = gwas$beta, varbeta = gwas$varbeta,
                  N = gwas$N, type = gwas_type, snp = gwas$snp)
eqtl_list <- list(beta = eqtl$beta, varbeta = eqtl$varbeta,
                  N = eqtl$N, type = "quant", snp = eqtl$snp)

res <- coloc.abf(dataset1 = gwas_list, dataset2 = eqtl_list)
post <- as.list(res$summary)
post$nsnps <- as.integer(res$summary["nsnps"])
writeLines(jsonlite::toJSON(post, auto_unbox = TRUE), output)
"""


def _payload(beta, varbeta, n, snp) -> dict:
    return {"beta": list(beta), "varbeta": list(varbeta),
            "N": float(n), "snp": list(snp)}


def run_coloc_pair(
    gwas_window: pd.DataFrame,
    eqtl_data: pd.DataFrame,
    gene_name: str,
    *,
    gwas_type: str = "cc",
) -> dict[str, float | int]:
    """Single-gene COLOC via a short R script."""
    if not {"beta", "varbeta", "snp"}.issubset(gwas_window.columns):
        gwas_window = gwas_window.assign(
            beta=gwas_window["BETA"].astype(float),
            varbeta=gwas_window["SE"].astype(float) ** 2,
            snp=gwas_window["SNP"].astype(str),
        )
    if not {"beta", "varbeta", "snp"}.issubset(eqtl_data.columns):
        eqtl_data = eqtl_data.assign(
            beta=eqtl_data["BETA"].astype(float),
            varbeta=eqtl_data["SE"].astype(float) ** 2,
            snp=eqtl_data["SNP"].astype(str),
        )

    gwas_n_med = float(gwas_window["N"].median()) if "N" in gwas_window.columns else float("nan")
    eqtl_n_med = float(eqtl_data["N"].median()) if "N" in eqtl_data.columns else float("nan")

    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        (td_path / "gwas.json").write_text(json.dumps(_payload(
            gwas_window["beta"], gwas_window["varbeta"],
            gwas_n_med, gwas_window["snp"])))
        (td_path / "eqtl.json").write_text(json.dumps(_payload(
            eqtl_data["beta"], eqtl_data["varbeta"],
            eqtl_n_med, eqtl_data["snp"])))
        r_script_path = td_path / "coloc.R"
        r_script_path.write_text(COLOC_R_SCRIPT)
        output_path = td_path / "out.json"

        cmd = ["Rscript", str(r_script_path),
               str(td_path / "gwas.json"),
               str(td_path / "eqtl.json"),
               gwas_type, str(output_path)]
        try:
            subprocess.run(cmd, check=True, capture_output=True, text=True)
        except FileNotFoundError:
            raise RuntimeError(
                "Rscript missing — coloc requires R and install.packages('coloc')")
        except subprocess.CalledProcessError as exc:
            sys.stderr.write(exc.stderr)
            raise

        data = json.loads(output_path.read_text())

    return {
        "GENE":   gene_name,
        "PP.H0":  float(data.get("PP.H0.abf", float("nan"))),
        "PP.H1":  float(data.get("PP.H1.abf", float("nan"))),
        "PP.H2":  float(data.get("PP.H2.abf", float("nan"))),
        "PP.H3":  float(data.get("PP.H3.abf", float("nan"))),
        "PP.H4":  float(data.get("PP.H4.abf", float("nan"))),
        "N_SNPs": int(data.get("nsnps", len(gwas_window))),
    }


def colocalize_twas_hits(
    twas_results: pd.DataFrame,
    gwas: pd.DataFrame,
    eqtl_dir: Path,
    tissue: str,
    output_dir: Path,
    *,
    window_kb: int = 500,
    gwas_type: str = "cc",
) -> pd.DataFrame:
    """Loop over TWAS-significant genes and COLOC each against the GWAS."""
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for _, row in twas_results.iterrows():
        gene = str(row.get("GENE") or row.get("gene_name") or row.get("gene"))
        chrom = int(row["CHR"])
        start = int(row.get("P0") or row.get("start") or row["BP"])
        end   = int(row.get("P1") or row.get("end")   or row["BP"])
        w_start = max(0, start - window_kb * 1000)
        w_end   = end + window_kb * 1000
        gwas_window = gwas[(gwas["CHR"] == chrom) &
                           (gwas["BP"] >= w_start) &
                           (gwas["BP"] <= w_end)].copy()
        if gwas_window.empty:
            print(f"  [{gene}] no GWAS SNPs in window — skipping")
            continue

        eqtl_file = eqtl_dir / tissue / f"{gene}.eqtl.txt"
        if not eqtl_file.exists():
            print(f"  [{gene}] eQTL file missing ({eqtl_file}) — skipping")
            continue
        eqtl = pd.read_csv(eqtl_file, sep="\t")

        # Restrict to shared SNPs by rsID for stability of COLOC.
        shared = gwas_window["SNP"].isin(eqtl["SNP"])
        gwas_window = gwas_window.loc[shared]
        eqtl_in = eqtl.loc[eqtl["SNP"].isin(gwas_window["SNP"])]
        if len(gwas_window) < 10:
            print(f"  [{gene}] only {len(gwas_window)} shared SNPs — skipping")
            continue

        print(f"  [{gene}] chr{chrom}:{w_start}-{w_end} "
              f"({len(gwas_window)} SNPs)")
        result = run_coloc_pair(gwas_window, eqtl_in, gene,
                                gwas_type=gwas_type)
        result["TISSUE"] = tissue
        print(f"  [{gene}] PP.H4 = {result['PP.H4']:.3f}")
        rows.append(result)

    out_df = pd.DataFrame(rows)
    out_path = output_dir / f"coloc_{tissue}.txt"
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"✓ Colocalisation saved: {len(out_df):,} genes / {out_path}")
    return out_df


def filter_by_pp4(coloc_df: pd.DataFrame, threshold: float = 0.8) -> pd.DataFrame:
    keep = coloc_df.loc[coloc_df["PP.H4"] > threshold].copy()
    print(f"  PP.H4 > {threshold}: {len(keep):,} / {len(coloc_df):,} retained")
    return keep


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--twas-results", type=Path, required=True)
    parser.add_argument("--gwas", type=Path, required=True)
    parser.add_argument("--eqtl-dir", type=Path, required=True)
    parser.add_argument("--tissue", required=True)
    parser.add_argument("--window-kb", type=int, default=500)
    parser.add_argument("--pp4-threshold", type=float, default=0.8)
    parser.add_argument("--gwas-type", choices=["cc", "quant"],
                        default="cc")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    print("=== Colocalisation analysis ===")
    twas = pd.read_csv(args.twas_results, sep=None, engine="python")
    gwas = pd.read_csv(args.gwas, sep="\t")

    coloc = colocalize_twas_hits(
        twas, gwas, args.eqtl_dir, args.tissue, args.output_dir,
        window_kb=args.window_kb, gwas_type=args.gwas_type,
    )
    keep = filter_by_pp4(coloc, args.pp4_threshold)
    out_keep = args.output_dir / f"high_confidence_{args.tissue}.csv"
    keep.to_csv(out_keep, index=False)
    print(f"✓ Colocalisation completed: {len(keep):,} high-confidence genes / "
          f"{out_keep}")


if __name__ == "__main__":
    main()
