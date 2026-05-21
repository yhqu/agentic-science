#!/usr/bin/env python3
"""K-means clustering with sensible defaults.

Uses k-means++ initialization and n_init=50 for stable results. Returns
labels plus the fitted KMeans model.

Inputs (Python API):
    kmeans_clustering(X, n_clusters, n_init=50, random_state=42)
        -> (labels, fitted_model)

Inputs (CLI):
    --input PATH         Data CSV.
    --n-clusters K
    --n-init N           Number of restarts (default 50).
    --random-state N     RNG seed (default 42).
    --output PATH        Optional CSV: sample_id, cluster_label.

Outputs:
    Cluster labels (0-indexed); fitted sklearn KMeans model.

Example:
    python3 kmeans_clustering.py --input X.csv --n-clusters 5 --n-init 100 --output labels.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
    from sklearn.cluster import KMeans
except ImportError:
    sys.exit("Install with: pip install numpy pandas scikit-learn")


def kmeans_clustering(
    X: np.ndarray,
    n_clusters:    int,
    n_init:        int = 50,
    random_state:  int = 42,
    init:          str = "k-means++",
) -> tuple[np.ndarray, KMeans]:
    """Fit KMeans and return (labels, model)."""
    model = KMeans(
        n_clusters   = n_clusters,
        n_init       = n_init,
        random_state = random_state,
        init         = init,
    )
    labels = model.fit_predict(X)
    sizes  = np.bincount(labels, minlength=n_clusters)
    print(f"k-means: {n_clusters} clusters (n_init={n_init}, init={init})")
    print(f"   cluster sizes: {dict(enumerate(sizes))}")
    print(f"   inertia: {model.inertia_:.3f}")
    return labels, model


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input",        required=True, type=Path)
    parser.add_argument("--n-clusters",   type=int, required=True)
    parser.add_argument("--n-init",       type=int, default=50)
    parser.add_argument("--random-state", type=int, default=42)
    parser.add_argument("--output",       type=Path, default=None)
    args = parser.parse_args()

    sep = "\t" if args.input.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(args.input, sep=sep, index_col=0)
    X   = df.to_numpy(dtype=float)

    labels, _ = kmeans_clustering(
        X,
        n_clusters   = args.n_clusters,
        n_init       = args.n_init,
        random_state = args.random_state,
    )
    print(f"✓ k-means completed: {len(labels)} samples labeled")

    out = pd.DataFrame({"sample_id": df.index, "cluster_label": labels})
    if args.output is None:
        out.to_csv(sys.stdout, index=False)
    else:
        out.to_csv(args.output, index=False)
        print(f"✓ wrote labels to {args.output}")


if __name__ == "__main__":
    main()
