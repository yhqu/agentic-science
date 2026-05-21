#!/usr/bin/env python3
"""Compare local TWAS hits against published results in the TWAS Hub.

The TWAS Hub (https://twas-hub.org/) publishes pre-computed TWAS for well-
characterised traits across GTEx tissues. This script fetches the hub's
per-trait table for a declared trait + tissue, joins on gene symbol, and
reports concordance (sign + significance) plus a small summary table.

Example:
    python scripts/validate_with_twas_hub.py \\
        --twas-results results/spredixxcan/Artery_Coronary.csv \\
        --trait coronary_artery_disease \\
        --tissue Artery_Coronary \\
        --output validation_summary.csv
"""
from __future__ import annotations

import argparse
import io
import sys
from pathlib import Path

try:
    import pandas as pd
    import requests
except ImportError:
    sys.exit("Install required packages with: pip install pandas requests")


HUB_URL = "https://twas-hub.org/trait/{trait}/data/{tissue}.txt"


def fetch_hub_results(trait: str, tissue: str) -> pd.DataFrame:
    """Pull a per-trait TWAS Hub table for one tissue."""
    url = HUB_URL.format(trait=trait, tissue=tissue)
    print(f"  GET {url}")
    resp = requests.get(url, timeout=120)
    if resp.status_code != 200:
        raise RuntimeError(
            f"TWAS Hub returned {resp.status_code} for {trait}/{tissue}. "
            f"Confirm the trait slug at https://twas-hub.org/.")
    return pd.read_csv(io.StringIO(resp.text), sep="\t")


def compare(local: pd.DataFrame, hub: pd.DataFrame,
            *, p_threshold: float = 0.05) -> pd.DataFrame:
    """Join local + hub by gene, report concordance."""
    gene_col_local = "GENE" if "GENE" in local.columns else local.columns[0]
    gene_col_hub   = "GENE" if "GENE" in hub.columns else hub.columns[0]
    z_col_local = next((c for c in ("TWAS.Z", "ZSCORE", "zscore")
                        if c in local.columns), None)
    z_col_hub = next((c for c in ("TWAS.Z", "ZSCORE")
                      if c in hub.columns), None)
    p_col_local = next((c for c in ("TWAS.P", "PVALUE", "pvalue", "P")
                        if c in local.columns), None)
    p_col_hub = next((c for c in ("TWAS.P", "PVALUE")
                      if c in hub.columns), None)

    if not all([z_col_local, z_col_hub, p_col_local, p_col_hub]):
        raise ValueError("could not align Z and P columns between local and hub")

    merged = local[[gene_col_local, z_col_local, p_col_local]].merge(
        hub[[gene_col_hub, z_col_hub, p_col_hub]].rename(columns={
            gene_col_hub: "GENE_hub",
            z_col_hub:    "Z_hub",
            p_col_hub:    "P_hub",
        }),
        left_on=gene_col_local, right_on="GENE_hub",
    )
    merged = merged.rename(columns={
        gene_col_local: "GENE",
        z_col_local:    "Z_local",
        p_col_local:    "P_local",
    })
    merged["sign_concordant"] = (
        (merged["Z_local"] * merged["Z_hub"]) > 0
    )
    merged["both_significant"] = (
        (merged["P_local"] < p_threshold) & (merged["P_hub"] < p_threshold)
    )
    return merged


def summarise(merged: pd.DataFrame) -> dict[str, float | int]:
    n = len(merged)
    if n == 0:
        return {"n_shared": 0, "sign_concordance": float("nan"),
                "both_sig": 0, "either_sig": 0}
    both_sig = int(merged["both_significant"].sum())
    sig_local = (merged["P_local"] < 0.05).sum()
    sig_hub   = (merged["P_hub"]   < 0.05).sum()
    return {
        "n_shared":           n,
        "sign_concordance":   float(merged["sign_concordant"].mean()),
        "both_sig":           both_sig,
        "either_sig":         int(((merged["P_local"] < 0.05) |
                                   (merged["P_hub"]   < 0.05)).sum()),
        "sig_local":          int(sig_local),
        "sig_hub":            int(sig_hub),
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--twas-results", type=Path, required=True)
    parser.add_argument("--trait", required=True,
                        help="TWAS Hub trait slug, e.g. coronary_artery_disease")
    parser.add_argument("--tissue", required=True)
    parser.add_argument("--p-threshold", type=float, default=0.05)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    print("=== TWAS Hub validation ===")
    local = pd.read_csv(args.twas_results, sep=None, engine="python")
    hub   = fetch_hub_results(args.trait, args.tissue)
    merged = compare(local, hub, p_threshold=args.p_threshold)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(args.output, index=False)
    summary = summarise(merged)
    print(f"  shared genes        : {summary['n_shared']:,}")
    print(f"  sign concordance    : {summary['sign_concordance']:.1%}")
    print(f"  both significant    : {summary['both_sig']:,}")
    print(f"  any significant     : {summary['either_sig']:,}")
    print(f"✓ TWAS Hub validation completed: {summary['n_shared']:,} shared "
          f"genes / {args.output}")


if __name__ == "__main__":
    main()
