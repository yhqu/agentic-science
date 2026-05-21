#!/usr/bin/env python3
"""Density-based clustering with HDBSCAN.

HDBSCAN finds clusters automatically and marks low-density points as
noise (label = -1). Tune min_cluster_size; start small (5-10) for small
datasets and increase for larger datasets.

Inputs (Python API):
    hdbscan_clustering(X, min_cluster_size, min_samples=None)
        -> (labels, fitted_model)

Inputs (CLI):
    --input PATH               Data CSV.
    --min-cluster-size N       Smallest cluster to accept (default 10).
    --min-samples N            Density threshold for core points (default = min-cluster-size).
    --output PATH              Optional CSV: sample_id, cluster_label.

Outputs:
    Labels (0..k-1 for clusters; -1 for noise); fitted HDBSCAN model.

Example:
    python3 density_clustering.py --input X.csv --min-cluster-size 10 --output labels.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install numpy pandas")


def hdbscan_clustering(
    X: np.ndarray,
    min_cluster_size: int = 10,
    min_samples:      int | None = None,
) -> tuple[np.ndarray, object]:
    """Fit HDBSCAN. Returns (labels, model). -1 in labels = noise."""
    try:
        import hdbscan
    except ImportError:
        sys.exit("Install with: pip install hdbscan")

    if min_samples is None:
        min_samples = min_cluster_size

    model  = hdbscan.HDBSCAN(
        min_cluster_size = min_cluster_size,
        min_samples      = min_samples,
    )
    labels = model.fit_predict(X)

    n_clusters = int(labels.max()) + 1 if (labels >= 0).any() else 0
    n_noise    = int((labels == -1).sum())
    print(f"HDBSCAN: {n_clusters} clusters found, {n_noise} noise points "
          f"(min_cluster_size={min_cluster_size}, min_samples={min_samples})")
    if n_clusters > 0:
        sizes = np.bincount(labels[labels >= 0])
        print(f"   cluster sizes: {dict(enumerate(sizes))}")
    return labels, model


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input",            required=True, type=Path)
    parser.add_argument("--min-cluster-size", type=int, default=10)
    parser.add_argument("--min-samples",      type=int, default=None)
    parser.add_argument("--output",           type=Path, default=None)
    args = parser.parse_args()

    sep = "\t" if args.input.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(args.input, sep=sep, index_col=0)
    X   = df.to_numpy(dtype=float)

    labels, _ = hdbscan_clustering(
        X,
        min_cluster_size = args.min_cluster_size,
        min_samples      = args.min_samples,
    )
    print(f"✓ HDBSCAN completed: {len(labels)} samples labeled")

    out = pd.DataFrame({"sample_id": df.index, "cluster_label": labels})
    if args.output is None:
        out.to_csv(sys.stdout, index=False)
    else:
        out.to_csv(args.output, index=False)
        print(f"✓ wrote labels to {args.output}")


if __name__ == "__main__":
    main()
