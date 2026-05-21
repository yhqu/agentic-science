#!/usr/bin/env python3
"""Sweep k across a range and report multiple cluster-quality criteria.

Computes silhouette, Calinski-Harabasz, Davies-Bouldin, and elbow (WCSS)
for k = k_min..k_max. Reports the k recommended by each criterion plus
a combined recommendation.

Inputs (Python API):
    find_optimal_clusters(X, method='kmeans', k_range=range(2,11), metrics=...)
        -> dict with per-k scores and a 'recommended_k' field.

Inputs (CLI):
    --input PATH            Data CSV.
    --method NAME           kmeans | hierarchical (default kmeans).
    --k-min N
    --k-max N
    --output PATH           Optional CSV (one row per k).

Outputs:
    Per-k criterion values and a consensus recommendation.

Example:
    python3 optimal_clusters.py --input X.csv --method kmeans --k-min 2 --k-max 12 --output k_scan.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
    from sklearn.cluster import KMeans, AgglomerativeClustering
    from sklearn.metrics import (silhouette_score, calinski_harabasz_score,
                                 davies_bouldin_score)
except ImportError:
    sys.exit("Install with: pip install numpy pandas scikit-learn")


def _fit_and_label(X: np.ndarray, k: int, method: str) -> np.ndarray:
    if method == "kmeans":
        return KMeans(n_clusters=k, n_init=20, random_state=42).fit_predict(X)
    if method == "hierarchical":
        return AgglomerativeClustering(n_clusters=k, linkage="ward").fit_predict(X)
    raise ValueError(f"Unknown method: {method}")


def find_optimal_clusters(
    X: np.ndarray,
    method:  str = "kmeans",
    k_range: range | list[int] = range(2, 11),
    metrics: list[str] | None = None,
) -> dict:
    """Sweep k; return per-criterion best k plus an aggregated recommendation."""
    if metrics is None:
        metrics = ["silhouette", "calinski_harabasz", "davies_bouldin", "elbow"]

    rows = []
    for k in k_range:
        labels = _fit_and_label(X, k, method)
        row = {"k": k}
        if "silhouette" in metrics:
            row["silhouette"]        = float(silhouette_score(X, labels))
        if "calinski_harabasz" in metrics:
            row["calinski_harabasz"] = float(calinski_harabasz_score(X, labels))
        if "davies_bouldin" in metrics:
            row["davies_bouldin"]    = float(davies_bouldin_score(X, labels))
        if "elbow" in metrics:
            centers = np.array([X[labels == c].mean(axis=0) for c in range(k)])
            row["elbow_wcss"] = float(
                sum(((X[labels == c] - centers[c])**2).sum() for c in range(k))
            )
        rows.append(row)

    df = pd.DataFrame(rows).set_index("k")

    # Per-criterion recommendation
    recommendations = {}
    if "silhouette" in df:        recommendations["silhouette"]        = int(df["silhouette"].idxmax())
    if "calinski_harabasz" in df: recommendations["calinski_harabasz"] = int(df["calinski_harabasz"].idxmax())
    if "davies_bouldin" in df:    recommendations["davies_bouldin"]    = int(df["davies_bouldin"].idxmin())
    # Elbow: pick k with the largest second-derivative drop (rough heuristic)
    if "elbow_wcss" in df:
        wcss   = df["elbow_wcss"].to_numpy()
        diffs  = np.diff(np.diff(wcss))
        if len(diffs) > 0:
            best = int(df.index[np.argmax(diffs) + 1])
            recommendations["elbow"] = best

    # Aggregated recommendation: take silhouette as the primary, mention others
    primary = recommendations.get("silhouette", df.index[0])
    print(f"recommended k by each criterion: {recommendations}")
    print(f"   primary recommendation (silhouette): k={primary}")
    return {
        "table":          df,
        "recommendations": recommendations,
        "recommended_k":  primary,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input",  required=True, type=Path)
    parser.add_argument("--method", choices=["kmeans", "hierarchical"], default="kmeans")
    parser.add_argument("--k-min",  type=int, default=2)
    parser.add_argument("--k-max",  type=int, default=10)
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args()

    sep = "\t" if args.input.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(args.input, sep=sep, index_col=0)
    X   = df.to_numpy(dtype=float)

    result = find_optimal_clusters(
        X, method=args.method,
        k_range=range(args.k_min, args.k_max + 1),
    )
    print(f"✓ k-scan completed: k = {args.k_min}..{args.k_max}, "
          f"recommended k = {result['recommended_k']}")
    if args.output is None:
        result["table"].to_csv(sys.stdout)
    else:
        result["table"].to_csv(args.output)
        print(f"✓ wrote k-scan table to {args.output}")


if __name__ == "__main__":
    main()
