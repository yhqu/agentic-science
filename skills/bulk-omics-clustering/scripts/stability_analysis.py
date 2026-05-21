#!/usr/bin/env python3
"""Bootstrap stability of cluster assignments.

Resamples 80% of samples (without replacement), re-clusters, and counts
the fraction of sample pairs that retain the same "same / different cluster"
relationship. Reports mean ± SD across bootstraps.

Inputs (Python API):
    stability_analysis(X, n_clusters, method='kmeans', n_bootstrap=100,
                       sample_fraction=0.8, random_state=42)
        -> dict with mean, std, per_bootstrap

Inputs (CLI):
    --input PATH         Data CSV.
    --n-clusters K
    --method NAME        kmeans | hierarchical (default kmeans).
    --n-bootstrap N      Number of resamples (default 100).
    --sample-fraction F  Fraction of samples kept per bootstrap (default 0.8).
    --output PATH        Optional CSV (one row per bootstrap).

Outputs:
    Per-bootstrap stability score, mean, SD.

Example:
    python3 stability_analysis.py --input X.csv --n-clusters 4 \\
        --method kmeans --n-bootstrap 100 --output stab.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
    from sklearn.cluster import KMeans, AgglomerativeClustering
    from sklearn.metrics import adjusted_rand_score
except ImportError:
    sys.exit("Install with: pip install numpy pandas scikit-learn")


def _cluster(X: np.ndarray, k: int, method: str, seed: int) -> np.ndarray:
    if method == "kmeans":
        return KMeans(n_clusters=k, n_init=20, random_state=seed).fit_predict(X)
    if method == "hierarchical":
        return AgglomerativeClustering(n_clusters=k, linkage="ward").fit_predict(X)
    raise ValueError(f"Unknown method: {method}")


def stability_analysis(
    X:               np.ndarray,
    n_clusters:      int,
    method:          str = "kmeans",
    n_bootstrap:     int = 100,
    sample_fraction: float = 0.8,
    random_state:    int = 42,
) -> dict:
    """Bootstrap re-clustering; return mean/std stability."""
    rng = np.random.default_rng(random_state)
    n   = X.shape[0]
    keep_n = max(int(round(sample_fraction * n)), n_clusters + 1)

    full_labels = _cluster(X, n_clusters, method, seed=random_state)

    scores = []
    for b in range(n_bootstrap):
        idx       = rng.choice(n, size=keep_n, replace=False)
        new_lbls  = _cluster(X[idx], n_clusters, method, seed=random_state + b)
        ari       = adjusted_rand_score(full_labels[idx], new_lbls)
        scores.append(ari)

    arr = np.asarray(scores)
    out = {"mean": float(arr.mean()),
           "std":  float(arr.std()),
           "per_bootstrap": arr.tolist(),
           "n_bootstrap": n_bootstrap,
           "sample_fraction": sample_fraction}

    print(f"bootstrap stability over {n_bootstrap} samples: "
          f"mean ARI = {out['mean']:.3f} ± {out['std']:.3f}")
    if out["mean"] < 0.7:
        print("warning: mean stability < 0.7 — clusters are not robust", file=sys.stderr)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input",            required=True, type=Path)
    parser.add_argument("--n-clusters",       type=int, required=True)
    parser.add_argument("--method",           choices=["kmeans", "hierarchical"],
                                              default="kmeans")
    parser.add_argument("--n-bootstrap",      type=int, default=100)
    parser.add_argument("--sample-fraction",  type=float, default=0.8)
    parser.add_argument("--random-state",     type=int, default=42)
    parser.add_argument("--output",           type=Path, default=None)
    args = parser.parse_args()

    sep = "\t" if args.input.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(args.input, sep=sep, index_col=0)
    X   = df.to_numpy(dtype=float)

    result = stability_analysis(
        X,
        n_clusters       = args.n_clusters,
        method           = args.method,
        n_bootstrap      = args.n_bootstrap,
        sample_fraction  = args.sample_fraction,
        random_state     = args.random_state,
    )
    print(f"✓ stability analysis complete: {args.n_bootstrap} bootstraps")
    if args.output is not None:
        pd.DataFrame({"bootstrap": range(len(result["per_bootstrap"])),
                      "ari":       result["per_bootstrap"]}
                     ).to_csv(args.output, index=False)
        print(f"✓ wrote per-bootstrap scores to {args.output}")


if __name__ == "__main__":
    main()
