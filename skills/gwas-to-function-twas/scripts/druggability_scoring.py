#!/usr/bin/env python3
"""Annotate ranked genes with a druggability score.

The score is a composite of four components:
  - **protein class** (1 — kinase / GPCR / nuclear receptor / ion channel, 0.7 — enzyme, 0.4 — other)
  - **known drugs**  (0–1; whether OpenTargets / DGIdb lists any tractable molecule)
  - **clinical precedent** (0–1; number of indications with phase II+)
  - **assay availability** (binary, 0 or 1)

Components are weighted 0.30, 0.30, 0.25, 0.15 to give a 0–1 druggability score.
Without OpenTargets or DGIdb credentials, the script accepts a manual class
override via ``--manual-class TSV`` (columns: gene, class).

Example:
    python scripts/druggability_scoring.py \\
        --genes multilayer_consistency.csv \\
        --manual-class manual_classes.tsv \\
        --output druggability_scores.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas")


_CLASS_SCORE = {
    "kinase": 1.0, "gpcr": 1.0, "nuclear_receptor": 1.0,
    "ion_channel": 1.0, "transporter": 0.9,
    "enzyme": 0.7, "other_enzyme": 0.7,
    "secreted_protein": 0.8, "transcription_factor": 0.4,
    "structural": 0.3, "unknown": 0.4,
}


def _class_to_score(protein_class: str | None) -> float:
    if not protein_class:
        return _CLASS_SCORE["unknown"]
    return _CLASS_SCORE.get(protein_class.lower(), _CLASS_SCORE["unknown"])


def score_one(record: dict[str, object]) -> dict[str, object]:
    protein_class = str(record.get("protein_class", "")).strip() or None
    known_drugs   = float(record.get("known_drugs", 0.0))
    precedent     = float(record.get("clinical_precedent", 0.0))
    assay         = float(record.get("assay_available", 0.0))

    components = {
        "protein_class_score":      _class_to_score(protein_class),
        "known_drugs_score":        max(0.0, min(known_drugs, 1.0)),
        "clinical_precedent_score": max(0.0, min(precedent, 1.0)),
        "assay_score":              1.0 if assay else 0.0,
    }
    composite = (
        0.30 * components["protein_class_score"]
        + 0.30 * components["known_drugs_score"]
        + 0.25 * components["clinical_precedent_score"]
        + 0.15 * components["assay_score"]
    )
    rec = dict(record)
    rec.update(components)
    rec["druggability_score"] = round(composite, 3)
    rec["druggability_tier"] = (
        "high" if composite >= 0.7
        else "medium" if composite >= 0.45
        else "low"
    )
    return rec


def annotate_genes(
    genes_df: pd.DataFrame,
    *,
    manual_class: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Score every gene in ``genes_df``.

    If the source data frame does not carry the four druggability inputs,
    defaults are filled in (and the score is conservative).
    """
    df = genes_df.copy()
    if "protein_class" not in df.columns:
        df["protein_class"] = df["gene"].map(manual_class or {}).fillna("unknown")
    for col, default in (("known_drugs", 0.0), ("clinical_precedent", 0.0),
                         ("assay_available", 0.0)):
        if col not in df.columns:
            df[col] = default

    return pd.DataFrame([score_one(r) for r in df.to_dict(orient="records")])


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--genes", type=Path, required=True)
    parser.add_argument("--manual-class", type=Path, default=None,
                        help="TSV with columns: gene, class")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    print("=== Druggability scoring ===")
    df = pd.read_csv(args.genes, sep=None, engine="python")
    manual: dict[str, str] = {}
    if args.manual_class and args.manual_class.exists():
        tbl = pd.read_csv(args.manual_class, sep="\t")
        manual = dict(zip(tbl["gene"], tbl["class"]))
        print(f"  loaded {len(manual)} manual class assignments")

    scored = annotate_genes(df, manual_class=manual)
    scored = scored.sort_values("druggability_score", ascending=False)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    scored.to_csv(args.output, index=False)
    print(f"  high-tier  : {(scored['druggability_tier'] == 'high').sum()}")
    print(f"  medium-tier: {(scored['druggability_tier'] == 'medium').sum()}")
    print(f"  low-tier   : {(scored['druggability_tier'] == 'low').sum()}")
    print(f"✓ Druggability scoring completed: {len(scored):,} genes / "
          f"{args.output}")


if __name__ == "__main__":
    main()
