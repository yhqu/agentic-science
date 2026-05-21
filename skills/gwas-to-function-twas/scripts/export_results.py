#!/usr/bin/env python3
"""Assemble TWAS / COLOC / MR / druggability outputs into an Excel report.

The script writes one workbook with these sheets:
  - Executive summary
  - TWAS results
  - Colocalisation
  - Therapeutic directionality
  - Multi-layer consistency
  - Mendelian randomisation
  - Druggability
  - Ranked targets

Example:
    python scripts/export_results.py \\
        --twas-results results/spredixxcan/spredixxcan_all_tissues.csv \\
        --coloc-results results/coloc/coloc_Artery_Coronary.txt \\
        --therapeutic-recs therapeutic_recommendations.csv \\
        --multilayer multilayer_consistency.csv \\
        --mr-results mr_results/cis_mr.csv \\
        --druggability druggability_scores.csv \\
        --trait "Coronary Artery Disease" \\
        --output reports/CAD_Target_Report.xlsx
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install required packages with: pip install pandas openpyxl")


def _read(path: Path | None) -> pd.DataFrame:
    if path is None or not Path(path).exists():
        return pd.DataFrame()
    return pd.read_csv(path, sep=None, engine="python")


def _rank_targets(
    multilayer: pd.DataFrame, mr: pd.DataFrame, drug: pd.DataFrame
) -> pd.DataFrame:
    """Composite ranking using documented weights."""
    if multilayer.empty:
        return pd.DataFrame()
    out = multilayer.copy()
    # Confidence score: high=1.0, medium=0.6, low=0.3
    conf_map = {"high": 1.0, "medium": 0.6, "low": 0.3}
    out["confidence_score"] = out["confidence"].map(conf_map).fillna(0.3)

    if not mr.empty:
        out = out.merge(
            mr[["gene", "ivw_p", "Q_pval", "egger_intercept_p"]],
            on="gene", how="left",
        )
        out["mr_score"] = (
            (out["ivw_p"].fillna(1.0) < 0.05).astype(float) * 0.7
            + (out["Q_pval"].fillna(1.0) > 0.05).astype(float) * 0.15
            + (out["egger_intercept_p"].fillna(1.0) > 0.05).astype(float) * 0.15
        )
    else:
        out["mr_score"] = 0.0

    if not drug.empty:
        out = out.merge(drug[["gene", "druggability_score"]], on="gene",
                        how="left")
        out["drug_score"] = out["druggability_score"].fillna(0.4)
    else:
        out["drug_score"] = 0.4

    out["composite_score"] = (
        0.40 * out["confidence_score"]
        + 0.30 * out["mr_score"]
        + 0.30 * out["drug_score"]
    )
    out = out.sort_values("composite_score", ascending=False).reset_index(drop=True)
    out["rank"] = out.index + 1
    return out


def _executive_summary(
    trait: str, twas: pd.DataFrame, coloc: pd.DataFrame,
    multilayer: pd.DataFrame, ranked: pd.DataFrame,
) -> pd.DataFrame:
    rows = [
        ("trait", trait),
        ("TWAS gene tests", len(twas)),
        ("colocalised genes (PP.H4 > 0.8)", int((coloc["PP.H4"] > 0.8).sum())
         if not coloc.empty else 0),
        ("multilayer-consistent genes", int((multilayer["layers_agree"]).sum())
         if not multilayer.empty else 0),
        ("ranked targets (composite > 0.7)", int((ranked["composite_score"] > 0.7).sum())
         if not ranked.empty else 0),
    ]
    if not ranked.empty:
        top = ", ".join(ranked.head(5)["gene"].astype(str))
        rows.append(("top 5 targets", top))
    return pd.DataFrame(rows, columns=["metric", "value"])


def write_workbook(
    output: Path, trait: str,
    *,
    twas: pd.DataFrame, coloc: pd.DataFrame, therapeutic: pd.DataFrame,
    multilayer: pd.DataFrame, mr: pd.DataFrame, drug: pd.DataFrame,
) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    ranked = _rank_targets(multilayer, mr, drug)
    summary = _executive_summary(trait, twas, coloc, multilayer, ranked)

    sheets: list[tuple[str, pd.DataFrame]] = [
        ("Executive_Summary",      summary),
        ("TWAS_Results",           twas),
        ("Colocalisation",         coloc),
        ("Therapeutic_Direction",  therapeutic),
        ("Multilayer_Consistency", multilayer),
        ("Mendelian_Randomisation", mr),
        ("Druggability",           drug),
        ("Ranked_Targets",         ranked),
    ]

    with pd.ExcelWriter(output, engine="openpyxl") as writer:
        for name, df in sheets:
            if df.empty:
                print(f"  skipping empty sheet '{name}'")
                continue
            df.to_excel(writer, sheet_name=name[:31], index=False)
            print(f"  ✓ '{name}' ({len(df):,} rows)")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--twas-results",    type=Path, required=True)
    parser.add_argument("--coloc-results",   type=Path, default=None)
    parser.add_argument("--therapeutic-recs", type=Path, default=None)
    parser.add_argument("--multilayer",      type=Path, default=None)
    parser.add_argument("--mr-results",      type=Path, default=None)
    parser.add_argument("--druggability",    type=Path, default=None)
    parser.add_argument("--trait",           required=True)
    parser.add_argument("--output",          type=Path, required=True)
    args = parser.parse_args()

    print(f"=== Excel report for '{args.trait}' ===")
    write_workbook(
        args.output, args.trait,
        twas=_read(args.twas_results),
        coloc=_read(args.coloc_results),
        therapeutic=_read(args.therapeutic_recs),
        multilayer=_read(args.multilayer),
        mr=_read(args.mr_results),
        drug=_read(args.druggability),
    )
    print(f"✓ Excel report written: {args.output}")


if __name__ == "__main__":
    main()
