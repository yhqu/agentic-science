#!/usr/bin/env python3
"""Hierarchical (agglomerative) clustering with dendrogram output.

Wraps scipy.cluster.hierarchy. Supports ward/average/complete/single
linkage with euclidean/manhattan/cosine/correlation distance. Ward
requires euclidean (enforced).

Inputs (Python API):
    hierarchical_clustering(X, n_clusters, linkage_method, distance_metric)
        -> (linkage_matrix, cluster_labels)

Inputs (CLI):
    --input PATH              Data CSV.
    --n-clusters K
    --linkage-method NAME     ward (default) | average | complete | single
    --distance-metric NAME    euclidean (default) | manhattan | cosine | correlation
    --output PATH             Optional CSV: sample_id, cluster_label.

Outputs:
    Cluster labels (0-indexed); linkage matrix from scipy.

Example:
    python3 hierarchical_clustering.py --input X.csv --n-clusters 4 \\
        --linkage-method ward --distance-metric euclidean --output labels.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance  import pdist
except ImportError:
    sys.exit("Install with: pip install numpy pandas scipy")


def hierarchical_clustering(
    X: np.ndarray,
    n_clusters: int,
    linkage_method:   str = "ward",
    distance_metric:  str = "euclidean",
) -> tuple[np.ndarray, np.ndarray]:
    """Cluster X into n_clusters groups, return (linkage_matrix, labels)."""
    if linkage_method == "ward" and distance_metric != "euclidean":
        print(f"warning: ward requires euclidean; coercing from {distance_metric}",
              file=sys.stderr)
        distance_metric = "euclidean"

    if linkage_method == "ward":
        Z = linkage(X, method="ward")
    else:
        metric_l = "cityblock" if distance_metric == "manhattan" else distance_metric
        D = pdist(X, metric=metric_l)
        Z = linkage(D, method=linkage_method)

    labels = fcluster(Z, n_clusters, criterion="maxclust") - 1
    sizes  = np.bincount(labels)
    print(f"hierarchical clustering: {n_clusters} clusters, "
          f"linkage={linkage_method}, metric={distance_metric}")
    print(f"   cluster sizes: {dict(enumerate(sizes))}")
    return Z, labels


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--n-clusters",      type=int, required=True)
    parser.add_argument("--linkage-method",  default="ward",
                        choices=["ward", "average", "complete", "single"])
    parser.add_argument("--distance-metric", default="euclidean",
                        choices=["euclidean", "manhattan", "cosine", "correlation"])
    parser.add_argument("--output", type=Path, default=None,
                        help="Optional CSV (sample_id, cluster_label)")
    args = parser.parse_args()

    sep = "\t" if args.input.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(args.input, sep=sep, index_col=0)
    X   = df.to_numpy(dtype=float)

    _, labels = hierarchical_clustering(
        X,
        n_clusters       = args.n_clusters,
        linkage_method   = args.linkage_method,
        distance_metric  = args.distance_metric,
    )
    print(f"✓ hierarchical_clustering completed: {len(labels)} samples labeled")

    out = pd.DataFrame({"sample_id": df.index, "cluster_label": labels})
    if args.output is None:
        out.to_csv(sys.stdout, index=False)
    else:
        out.to_csv(args.output, index=False)
        print(f"✓ wrote labels to {args.output}")


if __name__ == "__main__":
    main()
