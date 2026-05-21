#!/usr/bin/env python3
"""Extract gene-phenotype burden test associations and assign significance tiers.

Reads gene-level rare-variant burden test results for a chosen phenotype,
applies a discovery p-value threshold, computes family-wise Bonferroni
significance and a Benjamini-Yekutieli (dependency-robust) FDR threshold,
deduplicates per gene per annotation class (predicted loss-of-function vs
missense / low-confidence loss-of-function) keeping the lowest p-value,
classifies a preliminary therapeutic direction from the burden BETA sign,
runs concordance analysis across annotation classes, and writes a single
JSON file consumed by every downstream step.

The input layout is configurable. The default expects a phenotype-partitioned
Parquet directory or a single CSV with the columns described in the
``REQUIRED_COLUMNS`` constant. See ``references/beta-interpretation.md``
for the direction interpretation logic and ``references/regression-guards.md``
for the failure modes this script defends against.

Example:
    python extract_significant_genes.py \\
        --data-dir ./burden_data \\
        --phenotype "Body mass index (BMI)" \\
        --discovery-threshold 1e-4 \\
        --fdr-q-threshold 0.05 \\
        --output runs/bmi/genebass_results.json
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path
from typing import Iterable, Optional, Sequence

try:
    import pandas as pd
except ImportError:
    print(
        "ERROR: pandas is required. Install with `pip install pandas pyarrow`.",
        file=sys.stderr,
    )
    sys.exit(1)


REQUIRED_COLUMNS: tuple[str, ...] = (
    "gene",
    "pheno_description",
    "annotation",
    "Pvalue",
    "BETA_Burden",
)
ANNOTATION_LABELS: dict[str, str] = {
    "pLoF": "pLoF",
    "missense|LC": "missense|LC",
}


def benjamini_yekutieli(pvalues: Sequence[float]) -> list[Optional[float]]:
    """Return Benjamini-Yekutieli (dependency-robust) adjusted p-values.

    Implements the Benjamini-Yekutieli 2001 step-up procedure. Inputs that
    are ``None`` or ``NaN`` propagate as ``None`` in the output to preserve
    row alignment.
    """
    indexed: list[tuple[int, float]] = []
    for idx, raw in enumerate(pvalues):
        if raw is None:
            continue
        try:
            value = float(raw)
        except (TypeError, ValueError):
            continue
        if math.isnan(value):
            continue
        indexed.append((idx, value))

    adjusted: list[Optional[float]] = [None] * len(pvalues)
    if not indexed:
        return adjusted

    indexed.sort(key=lambda pair: pair[1])
    total = len(indexed)
    harmonic = sum(1.0 / rank for rank in range(1, total + 1))

    running = 1.0
    for rank, (idx, value) in reversed(list(enumerate(indexed, start=1))):
        candidate = min(running, value * total * harmonic / rank)
        running = candidate
        adjusted[idx] = min(candidate, 1.0)
    return adjusted


def classify_direction(beta: Optional[float]) -> str:
    """Map a burden BETA value to a coarse direction label."""
    if beta is None:
        return "unknown"
    try:
        beta_val = float(beta)
    except (TypeError, ValueError):
        return "unknown"
    if math.isnan(beta_val):
        return "unknown"
    if beta_val < 0:
        return "inhibit"
    if beta_val > 0:
        return "activate"
    return "neutral"


def significance_tier(
    pvalue: float,
    bonferroni_threshold: float,
    fdr_q: Optional[float],
    fdr_q_threshold: float,
) -> str:
    """Label a row with the strictest significance tier it satisfies."""
    if pvalue <= bonferroni_threshold:
        return "bonferroni_significant"
    if fdr_q is not None and fdr_q <= fdr_q_threshold:
        return "fdr_supported"
    return "exploratory"


def load_burden_data(data_dir: Path, phenotype: str) -> pd.DataFrame:
    """Load burden test rows for the chosen phenotype.

    Supports two layouts: phenotype-partitioned parquet directories
    (``<data_dir>/<annotation>/pheno_description=<value>``) or a single
    CSV with all phenotypes (``<data_dir>/burden.csv``). The function
    auto-detects the layout.
    """
    parquet_dirs = list(data_dir.glob("*_filtered.parquet"))
    if parquet_dirs:
        frames: list[pd.DataFrame] = []
        for parquet_root in parquet_dirs:
            try:
                frame = pd.read_parquet(parquet_root, engine="pyarrow")
            except Exception as exc:  # pragma: no cover - upstream IO
                print(f"  failed to read {parquet_root}: {exc}", file=sys.stderr)
                continue
            frames.append(frame)
        if not frames:
            raise FileNotFoundError(
                f"No readable parquet partitions in {data_dir}"
            )
        df = pd.concat(frames, ignore_index=True)
    else:
        csv_path = data_dir / "burden.csv"
        if not csv_path.exists():
            raise FileNotFoundError(
                f"No parquet partitions or burden.csv found under {data_dir}"
            )
        df = pd.read_csv(csv_path)

    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(
            f"Input data is missing required columns: {missing}. "
            f"Need {list(REQUIRED_COLUMNS)}."
        )

    phenotype_pattern = re.escape(phenotype)
    mask = df["pheno_description"].astype(str).str.contains(
        phenotype_pattern, case=False, regex=True, na=False
    )
    matched = df.loc[mask].copy()
    return matched


def deduplicate_by_annotation(matched: pd.DataFrame) -> pd.DataFrame:
    """Keep the lowest-p row per (gene, annotation) pair."""
    matched = matched.copy()
    matched["Pvalue"] = pd.to_numeric(matched["Pvalue"], errors="coerce")
    matched = matched.dropna(subset=["Pvalue", "gene"])
    return (
        matched.sort_values("Pvalue")
        .drop_duplicates(subset=["gene", "annotation"], keep="first")
        .reset_index(drop=True)
    )


def annotate_significance(
    deduped: pd.DataFrame,
    discovery_threshold: float,
    fdr_q_threshold: float,
) -> tuple[pd.DataFrame, dict]:
    """Add bonferroni-adjusted p, Benjamini-Yekutieli q, and tier columns."""
    n_tests = len(deduped)
    bonferroni_threshold = 0.05 / max(n_tests, 1)
    by_qvalues = benjamini_yekutieli(deduped["Pvalue"].tolist())
    deduped = deduped.copy()
    deduped["bonferroni_adjusted_pvalue"] = deduped["Pvalue"] * n_tests
    deduped["bonferroni_adjusted_pvalue"] = deduped["bonferroni_adjusted_pvalue"].clip(
        upper=1.0
    )
    deduped["by_adjusted_qvalue"] = by_qvalues
    deduped["significance_tier"] = [
        significance_tier(
            row.Pvalue,
            bonferroni_threshold,
            row.by_adjusted_qvalue,
            fdr_q_threshold,
        )
        for row in deduped.itertuples()
    ]
    deduped = deduped.loc[deduped["Pvalue"] <= discovery_threshold].reset_index(
        drop=True
    )
    thresholds = {
        "discovery_threshold": discovery_threshold,
        "bonferroni_threshold": bonferroni_threshold,
        "fdr_q_threshold": fdr_q_threshold,
        "n_tests": n_tests,
        "fdr_method": "Benjamini-Yekutieli (2001)",
    }
    return deduped, thresholds


def compute_concordance(genes: pd.DataFrame) -> list[dict]:
    """Cross-reference pLoF and missense rows per gene for direction agreement."""
    concordance: list[dict] = []
    annot_pivot = genes.pivot_table(
        index="gene",
        columns="annotation",
        values="BETA_Burden",
        aggfunc="first",
    )
    for gene_name, row in annot_pivot.iterrows():
        plof_beta = row.get("pLoF")
        miss_beta = row.get("missense|LC")
        if pd.isna(plof_beta) and pd.isna(miss_beta):
            continue
        plof_dir = classify_direction(
            plof_beta if not pd.isna(plof_beta) else None
        )
        miss_dir = classify_direction(
            miss_beta if not pd.isna(miss_beta) else None
        )
        has_both = (
            plof_dir not in {"unknown", "neutral"}
            and miss_dir not in {"unknown", "neutral"}
        )
        is_concordant = has_both and plof_dir == miss_dir
        if has_both:
            confidence = "high" if is_concordant else "investigate"
        else:
            confidence = "partial"
        concordance.append(
            {
                "gene": gene_name,
                "pLoF_BETA": None
                if pd.isna(plof_beta)
                else float(plof_beta),
                "missense_BETA": None
                if pd.isna(miss_beta)
                else float(miss_beta),
                "pLoF_direction": plof_dir,
                "missense_direction": miss_dir,
                "concordant": bool(is_concordant),
                "confidence": confidence,
            }
        )
    return concordance


def assemble_payload(
    matched: pd.DataFrame,
    thresholds: dict,
    phenotype: str,
) -> dict:
    """Build the JSON payload consumed by downstream scripts."""
    records = []
    for row in matched.itertuples():
        records.append(
            {
                "gene": row.gene,
                "phenotype": phenotype,
                "annotation": row.annotation,
                "Pvalue": float(row.Pvalue) if not pd.isna(row.Pvalue) else None,
                "BETA_Burden": (
                    None
                    if pd.isna(row.BETA_Burden)
                    else float(row.BETA_Burden)
                ),
                "direction": classify_direction(row.BETA_Burden),
                "significance_tier": row.significance_tier,
                "bonferroni_adjusted_pvalue": (
                    None
                    if pd.isna(row.bonferroni_adjusted_pvalue)
                    else float(row.bonferroni_adjusted_pvalue)
                ),
                "by_adjusted_qvalue": (
                    None
                    if row.by_adjusted_qvalue is None
                    else float(row.by_adjusted_qvalue)
                ),
            }
        )
    concordance = compute_concordance(matched)
    return {
        "phenotype": phenotype,
        "genes": records,
        "significance_thresholds": thresholds,
        "concordance": concordance,
        "n_genes": len({r["gene"] for r in records}),
        "n_records": len(records),
    }


def parse_args(argv: Optional[Iterable[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--data-dir",
        required=True,
        type=Path,
        help="Directory containing the burden test parquet partitions or burden.csv",
    )
    parser.add_argument(
        "--phenotype",
        required=True,
        type=str,
        help="Phenotype name as it appears in the input (case-insensitive substring match)",
    )
    parser.add_argument(
        "--discovery-threshold",
        type=float,
        default=1e-4,
        help="Discovery p-value threshold (default 1e-4)",
    )
    parser.add_argument(
        "--fdr-q-threshold",
        type=float,
        default=0.05,
        help="Benjamini-Yekutieli q-value threshold (default 0.05)",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="Path to write the JSON payload",
    )
    return parser.parse_args(list(argv) if argv is not None else None)


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = parse_args(argv)
    if not args.data_dir.exists():
        print(f"ERROR: data-dir does not exist: {args.data_dir}", file=sys.stderr)
        return 2

    matched = load_burden_data(args.data_dir, args.phenotype)
    if matched.empty:
        print(
            f"ERROR: no rows match phenotype '{args.phenotype}' in {args.data_dir}",
            file=sys.stderr,
        )
        return 3

    deduped = deduplicate_by_annotation(matched)
    annotated, thresholds = annotate_significance(
        deduped,
        discovery_threshold=args.discovery_threshold,
        fdr_q_threshold=args.fdr_q_threshold,
    )
    payload = assemble_payload(annotated, thresholds, args.phenotype)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print(
        "SUCCESS: extracted "
        f"{payload['n_records']} records for {payload['n_genes']} genes "
        f"(phenotype='{args.phenotype}', thresholds={thresholds}) -> {args.output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
