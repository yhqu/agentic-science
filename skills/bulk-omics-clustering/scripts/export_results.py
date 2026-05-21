#!/usr/bin/env python3
"""Export the full clustering result bundle.

Writes:
    clustering_assignments.csv      sample_id, cluster_label
    clustering_statistics.csv       cluster, size
    clustering_validation_metrics.json   (silhouette, etc.)
    clustering_data_matrix.csv      the prepared matrix that was clustered
    cluster_analysis_object.pkl     fitted model / linkage matrix
    clustering_parameters.json      parameters and software versions

Inputs (Python API):
    export_all(X, labels, sample_names, feature_names, ...)

Inputs (CLI):
    --data PATH        Data CSV.
    --labels PATH      Labels CSV (sample_id, cluster_label).
    --output-dir PATH  Where to write the bundle.

Outputs:
    All files listed above.

Example:
    python3 export_results.py --data X.csv --labels labels.csv --output-dir results
"""
from __future__ import annotations

import argparse
import json
import pickle
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install numpy pandas")


def export_all(
    X:             np.ndarray,
    labels:        np.ndarray,
    sample_names:  list[str],
    feature_names: list[str],
    validation:    dict | None = None,
    model:         object | None = None,
    parameters:    dict | None = None,
    output_dir:    Path | str = "clustering_out",
) -> None:
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    print(f"exporting to {out}/")

    # Assignments
    df_lab = pd.DataFrame({"sample_id": sample_names, "cluster_label": labels})
    df_lab.to_csv(out / "clustering_assignments.csv", index=False)
    print(f"   wrote clustering_assignments.csv  ({len(df_lab)} rows)")

    # Statistics
    uniq, counts = np.unique(labels, return_counts=True)
    pd.DataFrame({"cluster": uniq, "size": counts}).to_csv(
        out / "clustering_statistics.csv", index=False)
    print(f"   wrote clustering_statistics.csv   ({len(uniq)} clusters)")

    # Validation metrics
    if validation is not None:
        (out / "clustering_validation_metrics.json").write_text(
            json.dumps(validation, indent=2))
        print("   wrote clustering_validation_metrics.json")

    # Data matrix used for clustering
    df_data = pd.DataFrame(X, index=sample_names, columns=feature_names)
    df_data.to_csv(out / "clustering_data_matrix.csv")
    print(f"   wrote clustering_data_matrix.csv  ({df_data.shape[0]} × {df_data.shape[1]})")

    # Model object
    if model is not None:
        with open(out / "cluster_analysis_object.pkl", "wb") as fh:
            pickle.dump(model, fh)
        print("   wrote cluster_analysis_object.pkl")

    # Parameter snapshot
    if parameters is None:
        parameters = {}
    parameters.setdefault("n_samples",  int(X.shape[0]))
    parameters.setdefault("n_features", int(X.shape[1]))
    parameters.setdefault("n_clusters", int(len(uniq[uniq >= 0])))
    (out / "clustering_parameters.json").write_text(
        json.dumps(parameters, indent=2, default=str))
    print("   wrote clustering_parameters.json")

    print(f"✓ export complete: bundle in {out}/")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data",       required=True, type=Path)
    parser.add_argument("--labels",     required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()

    sep = "\t" if args.data.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df_data = pd.read_csv(args.data, sep=sep, index_col=0)
    df_lab  = pd.read_csv(args.labels).set_index("sample_id").reindex(df_data.index)

    export_all(
        X             = df_data.to_numpy(dtype=float),
        labels        = df_lab["cluster_label"].to_numpy(dtype=int),
        sample_names  = list(df_data.index.astype(str)),
        feature_names = list(df_data.columns),
        output_dir    = args.output_dir,
    )


if __name__ == "__main__":
    main()
