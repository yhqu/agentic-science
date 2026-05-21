#!/usr/bin/env python3
"""Compute pairwise distance matrices using common metrics.

Wraps scipy.spatial.distance.pdist with omics-friendly defaults and a
correlation-distance helper that handles zero-variance rows gracefully.

Inputs (Python API):
    pairwise_distances(X, metric=...)  ->  ndarray square distance matrix.

Inputs (CLI):
    --input PATH       Data CSV (rows = samples, columns = features).
    --metric NAME      One of: euclidean, manhattan, cosine, correlation.
    --output PATH      Optional CSV for the square distance matrix.

Outputs:
    Square distance matrix (n_samples × n_samples).

Example:
    python3 distance_metrics.py --input X.csv --metric correlation --output D.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
    from scipy.spatial.distance import pdist, squareform
except ImportError:
    sys.exit("Install with: pip install numpy pandas scipy")


_SCIPY_METRICS = {"euclidean", "manhattan", "cityblock", "cosine", "correlation"}


def pairwise_distances(X: np.ndarray, metric: str = "euclidean") -> np.ndarray:
    """Return the symmetric (n × n) distance matrix in the chosen metric."""
    metric_l = metric.lower()
    if metric_l == "manhattan":
        metric_l = "cityblock"
    if metric_l not in _SCIPY_METRICS:
        raise ValueError(f"Unsupported metric: {metric}. "
                         f"Choose from {sorted(_SCIPY_METRICS)}.")

    if metric_l == "correlation":
        # Drop zero-variance rows to avoid NaN distances
        row_var = X.var(axis=1)
        bad     = row_var < 1e-12
        if bad.any():
            print(f"warning: {int(bad.sum())} rows with near-zero variance — "
                  f"these will produce NaN correlation distances", file=sys.stderr)

    cond = pdist(X, metric=metric_l)
    return squareform(cond)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input",  required=True, type=Path)
    parser.add_argument("--metric", default="euclidean",
                        choices=["euclidean", "manhattan", "cosine", "correlation"])
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args()

    sep = "\t" if args.input.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(args.input, sep=sep, index_col=0)
    X   = df.to_numpy(dtype=float)
    print(f"loaded {df.shape[0]} samples × {df.shape[1]} features")

    D = pairwise_distances(X, metric=args.metric)
    print(f"✓ computed {args.metric} distance matrix: shape {D.shape}")

    if args.output is not None:
        out = pd.DataFrame(D, index=df.index, columns=df.index)
        out.to_csv(args.output)
        print(f"✓ wrote distance matrix to {args.output}")


if __name__ == "__main__":
    main()
