#!/usr/bin/env python3
"""Pull variant-level annotation for the SNPs underlying TWAS-significant genes.

This is a thin adapter to the variant-annotation skill: for each TWAS hit, the
script extracts the SNPs inside the gene region from the harmonised GWAS,
writes a per-gene VCF in the format expected by
``genetic-variant-annotation``, and emits a manifest CSV that downstream
annotation pipelines consume.

Example:
    python scripts/integrate_variant_annotation.py \\
        --twas-results results/spredixxcan/significant.txt \\
        --gwas gwas_harmonized.txt \\
        --output-dir vcf_per_gene/
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas")


VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##source=gwas-to-function-twas integrate_variant_annotation.py\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)


def _gwas_to_vcf(gwas_subset: pd.DataFrame) -> str:
    rows = []
    for _, r in gwas_subset.iterrows():
        chrom = str(r["CHR"])
        pos   = int(r["BP"])
        snp   = str(r["SNP"])
        ref   = str(r["A2"]).upper()
        alt   = str(r["A1"]).upper()
        info  = f"BETA={r['BETA']:.4g};SE={r['SE']:.4g};P={r['P']:.4g}"
        if "N" in gwas_subset.columns:
            info += f";N={int(r['N'])}"
        rows.append(f"{chrom}\t{pos}\t{snp}\t{ref}\t{alt}\t.\tPASS\t{info}")
    return VCF_HEADER + "\n".join(rows) + "\n"


def write_per_gene_vcfs(
    twas: pd.DataFrame, gwas: pd.DataFrame, output_dir: Path,
    *, window_kb: int = 200,
) -> pd.DataFrame:
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_rows: list[dict[str, object]] = []
    for _, row in twas.iterrows():
        gene = str(row.get("GENE") or row.get("gene_name") or row.get("gene"))
        chrom = int(row["CHR"])
        start = int(row.get("P0") or row.get("BP"))
        end   = int(row.get("P1") or row.get("BP"))
        w_start = max(0, start - window_kb * 1000)
        w_end   = end + window_kb * 1000
        subset = gwas[(gwas["CHR"] == chrom) &
                      (gwas["BP"].between(w_start, w_end))]
        if subset.empty:
            print(f"  [{gene}] no variants in ±{window_kb} kb — skipping")
            continue
        vcf_path = output_dir / f"{gene}.vcf"
        vcf_path.write_text(_gwas_to_vcf(subset))
        print(f"  [{gene}] {len(subset)} variants -> {vcf_path}")
        manifest_rows.append({
            "gene": gene, "chrom": chrom,
            "start": w_start, "end": w_end,
            "vcf_path": str(vcf_path),
            "n_variants": int(len(subset)),
        })
    manifest = pd.DataFrame(manifest_rows)
    manifest_path = output_dir / "manifest.csv"
    manifest.to_csv(manifest_path, index=False)
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--twas-results", type=Path, required=True)
    parser.add_argument("--gwas", type=Path, required=True)
    parser.add_argument("--window-kb", type=int, default=200)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    print("=== Per-gene VCF extraction for variant annotation ===")
    twas = pd.read_csv(args.twas_results, sep=None, engine="python")
    gwas = pd.read_csv(args.gwas, sep="\t")

    manifest = write_per_gene_vcfs(twas, gwas, args.output_dir,
                                   window_kb=args.window_kb)
    print(f"✓ VCF extraction completed: {len(manifest):,} genes / "
          f"{args.output_dir}")


if __name__ == "__main__":
    main()
