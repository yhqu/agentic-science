#!/usr/bin/env python3
"""Cluster-quality validation: internal and external metrics.

Internal (no labels needed):
    silhouette, davies_bouldin, calinski_harabasz.

External (when ground-truth labels exist):
    adjusted_rand_index, normalized_mutual_info, fowlkes_mallows.

Inputs (Python API):
    validate_clustering(X, labels, true_labels=None, metrics='all')
        -> dict of metric_name -> value

Inputs (CLI):
    --data PATH            Data CSV (rows = samples).
    --labels PATH          CSV with sample_id, cluster_label.
    --true-labels PATH     Optional CSV with sample_id, true_label.
    --output PATH          Optional JSON output.

Outputs:
    Validation metrics, printed and (optionally) written to JSON.

Example:
    python3 cluster_validation.py --data X.csv --labels labels.csv \\
        --true-labels truth.csv --output metrics.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
    from sklearn.metrics import (silhouette_score, davies_bouldin_score,
                                 calinski_harabasz_score,
                                 adjusted_rand_score,
                                 normalized_mutual_info_score,
                                 fowlkes_mallows_score)
except ImportError:
    sys.exit("Install with: pip install numpy pandas scikit-learn")


_INTERNAL = ("silhouette", "davies_bouldin", "calinski_harabasz")
_EXTERNAL = ("adjusted_rand", "normalized_mutual_info", "fowlkes_mallows")


def validate_clustering(
    X: np.ndarray,
    labels: np.ndarray,
    true_labels: np.ndarray | None = None,
    metrics: str | list[str] = "all",
) -> dict:
    """Compute requested validation metrics; return a dict."""
    if metrics == "all":
        metrics = list(_INTERNAL) + list(_EXTERNAL)

    out = {}
    unique = np.unique(labels[labels >= 0])
    if len(unique) < 2:
        print("warning: only one cluster (or only noise), internal metrics skipped",
              file=sys.stderr)
    else:
        mask = labels >= 0    # ignore HDBSCAN noise points
        if "silhouette" in metrics:
            out["silhouette"]        = float(silhouette_score(X[mask], labels[mask]))
        if "davies_bouldin" in metrics:
            out["davies_bouldin"]    = float(davies_bouldin_score(X[mask], labels[mask]))
        if "calinski_harabasz" in metrics:
            out["calinski_harabasz"] = float(calinski_harabasz_score(X[mask], labels[mask]))

    if true_labels is not None:
        if "adjusted_rand" in metrics:
            out["adjusted_rand"]          = float(adjusted_rand_score(true_labels, labels))
        if "normalized_mutual_info" in metrics:
            out["normalized_mutual_info"] = float(normalized_mutual_info_score(true_labels, labels))
        if "fowlkes_mallows" in metrics:
            out["fowlkes_mallows"]        = float(fowlkes_mallows_score(true_labels, labels))

    print("validation metrics:")
    for k, v in out.items():
        print(f"   {k:24s} = {v:.4f}")
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data",        required=True, type=Path)
    parser.add_argument("--labels",      required=True, type=Path)
    parser.add_argument("--true-labels", type=Path, default=None)
    parser.add_argument("--output",      type=Path, default=None)
    args = parser.parse_args()

    sep = "\t" if args.data.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df_data   = pd.read_csv(args.data, sep=sep, index_col=0)
    df_labels = pd.read_csv(args.labels)
    df_labels = df_labels.set_index("sample_id").reindex(df_data.index)
    X       = df_data.to_numpy(dtype=float)
    labels  = df_labels["cluster_label"].to_numpy(dtype=int)

    true_labels = None
    if args.true_labels is not None:
        df_true     = pd.read_csv(args.true_labels).set_index("sample_id")
        true_labels = df_true.reindex(df_data.index).iloc[:, 0].to_numpy()

    metrics = validate_clustering(X, labels, true_labels=true_labels)
    print(f"✓ validation completed: {len(metrics)} metrics computed")

    if args.output is not None:
        args.output.write_text(json.dumps(metrics, indent=2))
        print(f"✓ wrote metrics to {args.output}")


if __name__ == "__main__":
    main()
