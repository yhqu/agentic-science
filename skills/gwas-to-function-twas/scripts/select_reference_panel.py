#!/usr/bin/env python3
"""Pick GTEx tissues for TWAS, either from an LDSC heritability table or by a
biology-driven keyword lookup.

Two modes:
  --ldsc-results PATH   data-driven; pick the top-N tissues by heritability
                        enrichment p-value from a prior LDSC run.
  --trait-category KEY  biology-driven; pick from the curated trait→tissue map
                        in references/tissue_reference_guide.md.

Example:
    python scripts/select_reference_panel.py \\
        --trait-category cardiovascular --top-n 5 \\
        --output selected_tissues.txt
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas")


# Curated short trait-to-tissue map. Match `tissue_reference_guide.md`.
TRAIT_TISSUE_MAP = {
    "cardiovascular": [
        "Artery_Coronary", "Heart_Left_Ventricle", "Heart_Atrial_Appendage",
        "Artery_Aorta", "Artery_Tibial",
    ],
    "metabolic": [
        "Liver", "Adipose_Subcutaneous", "Adipose_Visceral_Omentum",
        "Pancreas", "Muscle_Skeletal",
    ],
    "immune": [
        "Whole_Blood", "Spleen", "Cells_EBV-transformed_lymphocytes",
        "Lung", "Small_Intestine_Terminal_Ileum",
    ],
    "neurological": [
        "Brain_Cortex", "Brain_Frontal_Cortex_BA9",
        "Brain_Hippocampus", "Brain_Caudate_basal_ganglia",
        "Nerve_Tibial",
    ],
    "psychiatric": [
        "Brain_Frontal_Cortex_BA9", "Brain_Anterior_cingulate_cortex_BA24",
        "Brain_Nucleus_accumbens_basal_ganglia", "Brain_Putamen_basal_ganglia",
        "Brain_Hippocampus",
    ],
    "renal": ["Kidney_Cortex", "Kidney_Medulla"],
    "respiratory": ["Lung", "Whole_Blood"],
    "gastrointestinal": [
        "Colon_Transverse", "Colon_Sigmoid",
        "Small_Intestine_Terminal_Ileum", "Liver",
    ],
    "reproductive_female": [
        "Ovary", "Uterus", "Vagina", "Breast_Mammary_Tissue",
    ],
    "reproductive_male": ["Testis", "Prostate"],
    "skin": ["Skin_Sun_Exposed_Lower_leg", "Skin_Not_Sun_Exposed_Suprapubic"],
    "endocrine": ["Thyroid", "Adrenal_Gland", "Pancreas"],
    "cancer": [
        "Whole_Blood", "Liver", "Lung", "Colon_Transverse",
        "Breast_Mammary_Tissue", "Prostate",
    ],
}


def select_from_ldsc(path: Path, top_n: int) -> list[str]:
    """Pick the top-N tissues by LDSC enrichment p-value.

    The LDSC table is expected to expose at least a tissue column and a
    p-value column; the heuristic below tolerates several common namings.
    """
    df = pd.read_csv(path, sep=None, engine="python")
    tissue_col = next((c for c in df.columns
                       if c.lower() in {"tissue", "name", "category"}), None)
    p_col = next((c for c in df.columns
                  if c.lower() in {"pvalue", "p", "enrichment_p",
                                   "coefficient_p_value"}), None)
    if tissue_col is None or p_col is None:
        raise ValueError(
            f"could not find tissue + p-value columns in {path}; "
            f"columns: {list(df.columns)}")
    ordered = df.sort_values(p_col).head(top_n)
    return ordered[tissue_col].astype(str).tolist()


def select_from_category(category: str, top_n: int) -> list[str]:
    if category not in TRAIT_TISSUE_MAP:
        raise ValueError(
            f"unknown category '{category}'. "
            f"Valid: {sorted(TRAIT_TISSUE_MAP)}")
    return TRAIT_TISSUE_MAP[category][:top_n]


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    g = parser.add_mutually_exclusive_group(required=True)
    g.add_argument("--ldsc-results", type=Path,
                   help="LDSC heritability enrichment table")
    g.add_argument("--trait-category", choices=sorted(TRAIT_TISSUE_MAP))
    parser.add_argument("--top-n", type=int, default=5)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    print("=== Tissue selection ===")
    if args.ldsc_results is not None:
        print(f"  source : LDSC heritability ({args.ldsc_results})")
        tissues = select_from_ldsc(args.ldsc_results, args.top_n)
    else:
        print(f"  source : biology-driven ({args.trait_category})")
        tissues = select_from_category(args.trait_category, args.top_n)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(tissues) + "\n")
    for t in tissues:
        print(f"  - {t}")
    print(f"✓ Tissue selection completed: {len(tissues)} tissues / "
          f"{args.output}")


if __name__ == "__main__":
    main()
