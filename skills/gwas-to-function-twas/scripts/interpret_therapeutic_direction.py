#!/usr/bin/env python3
"""Decide INHIBIT or ACTIVATE for each TWAS-significant gene.

The rule is mechanical: the sign of the TWAS Z-score (or effect estimate)
plus the declared trait direction yields a therapeutic recommendation. Higher
predicted expression that increases disease risk implies the gene should be
inhibited; higher expression that decreases disease risk implies activation.

Example:
    python scripts/interpret_therapeutic_direction.py \\
        --coloc-results results/coloc/high_confidence_Artery_Coronary.csv \\
        --trait-direction risk \\
        --trait-name "Coronary Artery Disease" \\
        --output therapeutic_recommendations.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Literal

try:
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas")


TraitDirection = Literal["risk", "protective", "quantitative"]


_DRUG_MODALITIES_INHIBIT = (
    "small-molecule inhibitor, antagonist, antibody, "
    "siRNA / ASO, PROTAC, CRISPR-i"
)
_DRUG_MODALITIES_ACTIVATE = (
    "small-molecule agonist, allosteric activator, gene therapy, "
    "mRNA, AAV overexpression, CRISPR-a"
)


def interpret(
    gene: str,
    twas_z: float,
    *,
    trait_direction: TraitDirection = "risk",
    trait_name: str = "Disease",
    confidence: str = "medium",
) -> dict[str, object]:
    """Return the therapeutic-direction record for a single gene."""
    base: dict[str, object] = {
        "gene": gene,
        "twas_z_or_beta": float(twas_z),
        "twas_effect": "positive" if twas_z > 0 else "negative",
        "trait_name": trait_name,
        "trait_direction": trait_direction,
        "confidence": confidence,
    }

    if trait_direction == "risk":
        if twas_z > 0:
            base.update(
                association=f"Higher expression increases {trait_name} risk",
                therapeutic_strategy="INHIBIT",
                drug_modality=_DRUG_MODALITIES_INHIBIT,
                rationale=f"Reducing {gene} expression should reduce {trait_name} risk",
                mechanism="Decrease gene expression to decrease disease risk",
            )
        else:
            base.update(
                association=f"Higher expression decreases {trait_name} risk",
                therapeutic_strategy="ACTIVATE",
                drug_modality=_DRUG_MODALITIES_ACTIVATE,
                rationale=f"Increasing {gene} expression should reduce {trait_name} risk",
                mechanism="Increase gene expression to decrease disease risk",
            )

    elif trait_direction == "protective":
        if twas_z > 0:
            base.update(
                association=f"Higher expression increases {trait_name}",
                therapeutic_strategy="ACTIVATE",
                drug_modality=_DRUG_MODALITIES_ACTIVATE,
                rationale=f"Increasing {gene} expression should increase {trait_name}",
                mechanism="Increase gene expression to increase the protective trait",
            )
        else:
            base.update(
                association=f"Higher expression decreases {trait_name}",
                therapeutic_strategy="INHIBIT",
                drug_modality=_DRUG_MODALITIES_INHIBIT,
                rationale=f"Reducing {gene} expression should increase {trait_name}",
                mechanism="Decrease gene expression to increase the protective trait",
            )

    else:  # quantitative — report directionality but no INHIBIT/ACTIVATE call
        base.update(
            association=("Higher expression increases " if twas_z > 0
                         else "Higher expression decreases ") + trait_name,
            therapeutic_strategy="QUANTITATIVE",
            drug_modality="N/A (declare risk/protective direction first)",
            rationale="Therapeutic direction undefined without a risk/protective annotation",
            mechanism="N/A",
        )

    base["caution"] = _build_caution(base)
    return base


def _build_caution(record: dict[str, object]) -> str:
    notes: list[str] = []
    if abs(record["twas_z_or_beta"]) < 3:  # type: ignore[arg-type]
        notes.append("modest TWAS effect — verify with colocalisation and cis-MR")
    if record["confidence"] == "low":
        notes.append("low confidence — do not advance to validation without orthogonal evidence")
    if record["therapeutic_strategy"] == "QUANTITATIVE":
        notes.append("trait direction unspecified — call deferred")
    return "; ".join(notes) if notes else "none"


def annotate_genes(
    df: pd.DataFrame,
    *,
    trait_direction: TraitDirection,
    trait_name: str,
    z_column: str = "TWAS.Z",
    gene_column: str = "GENE",
    confidence_column: str | None = None,
) -> pd.DataFrame:
    """Apply ``interpret()`` row-wise to a TWAS / COLOC table."""
    records = []
    for _, row in df.iterrows():
        z = row.get(z_column)
        if pd.isna(z):
            continue
        conf = (str(row[confidence_column])
                if confidence_column and confidence_column in row
                else "medium")
        records.append(interpret(
            gene=str(row.get(gene_column)),
            twas_z=float(z),
            trait_direction=trait_direction,
            trait_name=trait_name,
            confidence=conf,
        ))
    out = pd.DataFrame(records)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--coloc-results", type=Path, required=True,
                        help="High-confidence TWAS+COLOC table")
    parser.add_argument("--trait-direction",
                        choices=["risk", "protective", "quantitative"],
                        default="risk")
    parser.add_argument("--trait-name", required=True)
    parser.add_argument("--z-column", default="TWAS.Z")
    parser.add_argument("--gene-column", default="GENE")
    parser.add_argument("--confidence-column", default=None)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    print("=== Therapeutic direction interpretation ===")
    df = pd.read_csv(args.coloc_results, sep=None, engine="python")
    out = annotate_genes(
        df,
        trait_direction=args.trait_direction,
        trait_name=args.trait_name,
        z_column=args.z_column,
        gene_column=args.gene_column,
        confidence_column=args.confidence_column,
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)
    n_inhibit = (out["therapeutic_strategy"] == "INHIBIT").sum()
    n_activate = (out["therapeutic_strategy"] == "ACTIVATE").sum()
    print(f"  INHIBIT  : {n_inhibit}")
    print(f"  ACTIVATE : {n_activate}")
    print(f"✓ Therapeutic recommendations completed: {len(out):,} genes / "
          f"{args.output}")


if __name__ == "__main__":
    main()
