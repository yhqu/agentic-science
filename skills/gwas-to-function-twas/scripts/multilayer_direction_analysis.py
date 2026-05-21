#!/usr/bin/env python3
"""Cross-check TWAS, eQTL, and (optional) cis-MR direction agreement per gene.

For each gene already classified by ``interpret_therapeutic_direction.py``,
this script:
  - reads the eQTL lead-SNP effect direction in the focal tissue
  - reads the GWAS effect direction at that same SNP
  - (if --mr-results provided) reads the cis-MR direction
  - declares a multi-layer confidence label: high / medium / low.

Output:
  multilayer_consistency.csv with columns:
    gene, twas_direction, eqtl_direction, gwas_at_eqtl_lead_direction,
    mr_direction, layers_agree, confidence, notes
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas numpy")


def _sign(x: float) -> int:
    if pd.isna(x) or x == 0:
        return 0
    return 1 if x > 0 else -1


def _eqtl_lead_record(eqtl: pd.DataFrame) -> pd.Series:
    """Return the row with the smallest eQTL p-value as the lead."""
    return eqtl.loc[eqtl["P"].idxmin()]


def assess_gene(
    gene: str,
    twas_z: float,
    eqtl: pd.DataFrame,
    gwas: pd.DataFrame,
    mr_beta: float | None = None,
    coloc_pp4: float | None = None,
) -> dict[str, object]:
    lead = _eqtl_lead_record(eqtl)
    lead_snp = lead["SNP"]
    eqtl_beta = float(lead["BETA"])

    gwas_match = gwas.loc[gwas["SNP"] == lead_snp]
    gwas_beta = float(gwas_match["BETA"].iloc[0]) if not gwas_match.empty else np.nan

    twas_sign = _sign(twas_z)
    eqtl_sign = _sign(eqtl_beta)
    gwas_sign = _sign(gwas_beta)
    mr_sign   = _sign(mr_beta) if mr_beta is not None else 0

    layers = [twas_sign, eqtl_sign * gwas_sign]   # TWAS direction = eQTL × GWAS sign
    if mr_beta is not None:
        layers.append(mr_sign)

    nonzero = [s for s in layers if s != 0]
    layers_agree = len(set(nonzero)) == 1 if nonzero else False

    confidence = "low"
    notes: list[str] = []
    if layers_agree:
        if coloc_pp4 is not None and coloc_pp4 > 0.8 and abs(twas_z) > 3:
            confidence = "high"
        else:
            confidence = "medium"
    else:
        notes.append("layer-direction disagreement")

    if 0 in layers:
        notes.append("some layers undefined (insufficient data)")

    return {
        "gene": gene,
        "lead_eqtl_snp": lead_snp,
        "twas_z": twas_z,
        "twas_direction": "+" if twas_sign > 0 else ("-" if twas_sign < 0 else "?"),
        "eqtl_lead_beta": eqtl_beta,
        "gwas_at_eqtl_lead_beta": gwas_beta,
        "implied_twas_direction_from_eqtl_gwas":
            "+" if eqtl_sign * gwas_sign > 0
            else "-" if eqtl_sign * gwas_sign < 0 else "?",
        "mr_beta": mr_beta if mr_beta is not None else np.nan,
        "coloc_pp4": coloc_pp4 if coloc_pp4 is not None else np.nan,
        "layers_agree": layers_agree,
        "confidence": confidence,
        "notes": "; ".join(notes) if notes else "consistent",
    }


def analyse(
    therapeutic_df: pd.DataFrame,
    gwas: pd.DataFrame,
    eqtl_dir: Path,
    tissue: str,
    *,
    coloc_df: pd.DataFrame | None = None,
    mr_df: pd.DataFrame | None = None,
) -> pd.DataFrame:
    rows = []
    for _, rec in therapeutic_df.iterrows():
        gene = str(rec["gene"])
        eqtl_file = eqtl_dir / tissue / f"{gene}.eqtl.txt"
        if not eqtl_file.exists():
            print(f"  [{gene}] eQTL file missing — skipping multilayer check")
            continue
        eqtl = pd.read_csv(eqtl_file, sep="\t")

        pp4 = None
        if coloc_df is not None:
            cmatch = coloc_df.loc[coloc_df["GENE"] == gene]
            if not cmatch.empty:
                pp4 = float(cmatch["PP.H4"].iloc[0])

        mr_beta = None
        if mr_df is not None:
            mr_match = mr_df.loc[mr_df["gene"] == gene]
            if not mr_match.empty:
                mr_beta = float(mr_match["ivw_b"].iloc[0])

        rows.append(assess_gene(
            gene=gene,
            twas_z=float(rec["twas_z_or_beta"]),
            eqtl=eqtl, gwas=gwas,
            mr_beta=mr_beta,
            coloc_pp4=pp4,
        ))
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--therapeutic-recs", type=Path, required=True)
    parser.add_argument("--gwas", type=Path, required=True)
    parser.add_argument("--eqtl-dir", type=Path, required=True)
    parser.add_argument("--tissue", required=True)
    parser.add_argument("--coloc-results", type=Path, default=None)
    parser.add_argument("--mr-results", type=Path, default=None)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    print("=== Multi-layer direction analysis ===")
    therapeutic = pd.read_csv(args.therapeutic_recs)
    gwas = pd.read_csv(args.gwas, sep="\t")
    coloc = (pd.read_csv(args.coloc_results, sep=None, engine="python")
             if args.coloc_results else None)
    mr = (pd.read_csv(args.mr_results, sep=None, engine="python")
          if args.mr_results else None)

    out = analyse(therapeutic, gwas, args.eqtl_dir, args.tissue,
                  coloc_df=coloc, mr_df=mr)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)

    by_conf = out["confidence"].value_counts().to_dict()
    print(f"  confidence breakdown: {by_conf}")
    print(f"✓ Multi-layer analysis completed: {len(out):,} genes / "
          f"{args.output}")


if __name__ == "__main__":
    main()
