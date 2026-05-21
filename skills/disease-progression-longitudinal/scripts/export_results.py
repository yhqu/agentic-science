"""Step 4 of the disease-progression workflow.

Serialize CSVs, pickle the model, dump metadata JSON, write SUMMARY.txt and
(optionally) a reportlab PDF.
"""

from __future__ import annotations

import json
import os
import pickle
import sys
from typing import Dict, Optional

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy")


def export_all(data: pd.DataFrame,
               metadata: pd.DataFrame,
               results: Dict,
               output_dir: str = "trajectory_results") -> str:
    """Write every downstream artefact from a trajectory run to `output_dir`.

    Args:
        data: features x samples DataFrame.
        metadata: sample metadata aligned to data columns.
        results: dict returned by `run_trajectory_analysis`.
        output_dir: target directory (created if missing).

    Returns:
        The output directory path.
    """
    os.makedirs(output_dir, exist_ok=True)
    print("\n=== Step 4: Export Results ===\n")

    pseudotime = pd.Series(results["pseudotime"]).reindex(data.columns)
    pt_df = pd.DataFrame({
        "sample_id":  list(data.columns),
        "patient_id": metadata.set_index("sample_id")
                              .reindex(data.columns)["patient_id"].values,
        "timepoint":  metadata.set_index("sample_id")
                              .reindex(data.columns)["timepoint"].values,
        "pseudotime": pseudotime.values,
    })
    pt_path = os.path.join(output_dir, "pseudotime_assignments.csv")
    pt_df.to_csv(pt_path, index=False)
    print(f"  pseudotime_assignments.csv   {len(pt_df)} samples")

    trajectory_features = results.get("trajectory_features")
    if trajectory_features is not None and not trajectory_features.empty:
        tf_path = os.path.join(output_dir, "trajectory_features.csv")
        trajectory_features.to_csv(tf_path, index=False)
        print(f"  trajectory_features.csv      {len(trajectory_features)} features")

    feature_stats = results.get("feature_stats")
    if feature_stats is not None and not feature_stats.empty:
        fs_path = os.path.join(output_dir, "all_feature_statistics.csv")
        feature_stats.to_csv(fs_path, index=False)
        print(f"  all_feature_statistics.csv   {len(feature_stats)} features")

    summaries = _patient_summaries(metadata, pseudotime)
    summaries_path = os.path.join(output_dir, "patient_summaries.csv")
    summaries.to_csv(summaries_path, index=False)
    print(f"  patient_summaries.csv        {len(summaries)} patients")

    model = results.get("model")
    if model is not None:
        try:
            with open(os.path.join(output_dir, "timeax_model.pkl"), "wb") as fh:
                pickle.dump(model, fh)
            print("  timeax_model.pkl             ok")
        except Exception as exc:
            print(f"  timeax_model.pkl SKIPPED: {exc}")

    meta_json = {
        "method": results.get("method"),
        "robustness_score": results.get("robustness_score"),
        "monotonicity_score": results.get("monotonicity_score"),
        "n_trajectory_features": results.get("n_trajectory_features", 0),
        "n_seed_features": len(results.get("seed_features", []) or []),
        "n_patients": int(metadata["patient_id"].nunique()),
        "n_samples": int(metadata.shape[0]),
    }
    with open(os.path.join(output_dir, "model_metadata.json"), "w",
              encoding="utf-8") as fh:
        json.dump(meta_json, fh, indent=2, default=_json_default)
    print("  model_metadata.json          ok")

    _write_summary_txt(output_dir, meta_json, summaries, trajectory_features)
    _maybe_write_pdf(output_dir, data, metadata, results, meta_json)

    print("\n=== Export Complete ===")
    print(f"All artefacts in: {output_dir}\n")
    return output_dir


def _patient_summaries(metadata: pd.DataFrame,
                       pseudotime: pd.Series) -> pd.DataFrame:
    pt_lookup = pseudotime.to_dict()
    rows = []
    for pid, sub in metadata.groupby("patient_id"):
        sub = sub.sort_values("timepoint")
        pt_vals = [pt_lookup.get(s) for s in sub["sample_id"]]
        pt_vals = [v for v in pt_vals if v is not None and not np.isnan(v)]
        if not pt_vals:
            continue
        dt = sub["timepoint"].max() - sub["timepoint"].min()
        pt_range = max(pt_vals) - min(pt_vals)
        rows.append({
            "patient_id": pid,
            "n_timepoints": int(len(sub)),
            "time_range": float(dt),
            "pseudotime_min": float(min(pt_vals)),
            "pseudotime_max": float(max(pt_vals)),
            "pseudotime_range": float(pt_range),
            "progression_rate": float(pt_range / dt) if dt > 0 else float("nan"),
        })
    return pd.DataFrame(rows).sort_values("progression_rate")


def _write_summary_txt(output_dir: str,
                       meta: Dict,
                       summaries: pd.DataFrame,
                       trajectory_features: Optional[pd.DataFrame]) -> None:
    lines = [
        "Disease progression trajectory analysis",
        "=" * 50, "",
        f"Method:                {meta['method']}",
        f"Patients:              {meta['n_patients']}",
        f"Samples:               {meta['n_samples']}",
        f"Seed features:         {meta['n_seed_features']}",
        f"Trajectory features:   {meta['n_trajectory_features']}",
        f"Within-patient monotonicity: {meta['monotonicity_score']}",
        f"LOO robustness:        {meta['robustness_score']}",
        "",
        "Top 10 fastest progressors:",
    ]
    top = summaries.sort_values("progression_rate", ascending=False).head(10)
    for _, row in top.iterrows():
        lines.append(f"  {row['patient_id']:<20s}  rate={row['progression_rate']:.4f}")
    if trajectory_features is not None and not trajectory_features.empty:
        lines.append("")
        lines.append("Top 10 trajectory features (by R^2):")
        for _, row in trajectory_features.head(10).iterrows():
            lines.append(f"  {row['feature']:<30s}  R^2={row['r_squared']:.3f}  "
                         f"q={row['padj']:.3g}")
    with open(os.path.join(output_dir, "SUMMARY.txt"), "w",
              encoding="utf-8") as fh:
        fh.write("\n".join(lines))
    print("  SUMMARY.txt                  ok")


def _maybe_write_pdf(output_dir: str,
                     data: pd.DataFrame,
                     metadata: pd.DataFrame,
                     results: Dict,
                     meta: Dict) -> None:
    try:
        from .generate_report import generate_report
    except ImportError:
        try:
            from generate_report import generate_report
        except ImportError:
            print("  PDF report skipped (generate_report not importable)")
            return
    try:
        generate_report(data=data, metadata=metadata, results=results,
                        output_dir=output_dir)
        print("  analysis_report.pdf          ok")
    except Exception as exc:
        print(f"  PDF report skipped: {exc}")


def _json_default(obj):
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    return str(obj)


def main() -> None:
    print("export_results is a library module — import it from Python.")


if __name__ == "__main__":
    main()
