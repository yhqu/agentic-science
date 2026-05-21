"""Final-step exporter: CSV summaries, analysis pickle, markdown report, PDF report.

The PDF generation requires `reportlab` and lives in generate_pdf_report.py;
markdown generation lives in generate_report.py.
"""

from __future__ import annotations

import datetime as dt
import os
import pickle
import sys
from typing import Any, Dict, Optional

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy")


def export_all(trials_df: pd.DataFrame,
               parameters: Optional[Dict[str, Any]] = None,
               output_dir: str = "landscape_results",
               config: Optional[Dict[str, Any]] = None) -> str:
    """Write every downstream artefact for a landscape run.

    Args:
        trials_df: DataFrame from compile_trials.
        parameters: query parameters dict (saved for reproducibility).
        output_dir: target directory (created if missing).
        config: optional disease config — passed through to report builders.

    Returns:
        The output directory path.
    """
    os.makedirs(output_dir, exist_ok=True)
    parameters = parameters or {}
    print("\n=== Exporting landscape results ===\n")

    analysis_object = _build_analysis_object(trials_df, parameters)
    with open(os.path.join(output_dir, "analysis_object.pkl"), "wb") as fh:
        pickle.dump(analysis_object, fh)
    print("  analysis_object.pkl          ok")

    mech_phase_matrix = _build_mechanism_phase_matrix(trials_df)
    mech_phase_matrix.to_csv(os.path.join(output_dir, "trials_by_mechanism.csv"))
    print("  trials_by_mechanism.csv      ok")

    filt_df = _filtered_subset(trials_df, parameters)
    if filt_df is not None:
        filt_df.to_csv(os.path.join(output_dir, "trials_filtered.csv"),
                       index=False)
        print(f"  trials_filtered.csv          {len(filt_df)} trials")

    try:
        try:
            from .generate_report import generate_markdown_report
        except ImportError:
            from generate_report import generate_markdown_report
        md_path = generate_markdown_report(trials_df, parameters,
                                            output_dir=output_dir, config=config)
        print(f"  landscape_report.md          ok ({md_path})")
    except Exception as exc:
        print(f"  landscape_report.md SKIPPED: {exc}")

    try:
        try:
            from .generate_pdf_report import generate_pdf_report
        except ImportError:
            from generate_pdf_report import generate_pdf_report
        pdf_path = generate_pdf_report(trials_df, parameters,
                                        output_dir=output_dir, config=config)
        print(f"  landscape_report.pdf         ok ({pdf_path})")
    except Exception as exc:
        print(f"  landscape_report.pdf SKIPPED: {exc}")

    print("\n=== Export Complete ===")
    print(f"All artefacts in: {output_dir}\n")
    return output_dir


def _build_analysis_object(df: pd.DataFrame,
                           parameters: Dict[str, Any]) -> Dict[str, Any]:
    by_mech = df["mechanism"].value_counts().to_dict()
    by_phase = df["phase_normalized"].value_counts().to_dict()
    by_sponsor = df["sponsor_normalized"].value_counts().to_dict()
    by_design = df["study_design_category"].value_counts().to_dict()
    matrix = (pd.crosstab(df["mechanism"], df["phase_normalized"])
                  .to_dict(orient="index"))

    return {
        "trials_df":             df,
        "parameters":            dict(parameters),
        "n_total":               int(len(df)),
        "n_by_mechanism":        by_mech,
        "n_by_phase":            by_phase,
        "n_by_sponsor":          by_sponsor,
        "n_industry":            int(df["is_industry"].sum()),
        "unique_mechanisms":     int(df["mechanism"].nunique()),
        "unique_sponsors":       int(df["sponsor_normalized"].nunique()),
        "mechanism_phase_matrix": matrix,
        "timestamp":             dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "n_with_geographic_data": int((df["n_countries"] > 0).sum()),
        "n_by_design":           by_design,
        "n_combination":         int(df["is_combination"].sum()),
        "n_pediatric":           int(df["is_pediatric"].sum()),
        "n_biosimilar":          int(df["is_biosimilar"].sum()),
        "enrollment_outliers":   int(df["enrollment_outlier"].sum()),
    }


def _build_mechanism_phase_matrix(df: pd.DataFrame) -> pd.DataFrame:
    pivot = pd.crosstab(df["mechanism"], df["phase_normalized"]).copy()
    pivot["Total"] = pivot.sum(axis=1)
    return pivot.sort_values("Total", ascending=False)


def _filtered_subset(df: pd.DataFrame,
                     parameters: Dict[str, Any]) -> Optional[pd.DataFrame]:
    mech_filter = parameters.get("highlight_mechanism")
    sponsor_filter = parameters.get("highlight_sponsor")
    if not mech_filter and not sponsor_filter:
        return None
    out = df.copy()
    if mech_filter:
        out = out[out["mechanism"] == mech_filter]
    if sponsor_filter:
        out = out[out["sponsor_normalized"].str.contains(
            sponsor_filter, case=False, na=False)]
    return out


def main() -> None:
    print("export_all is a library module — import it from Python.")


if __name__ == "__main__":
    main()
