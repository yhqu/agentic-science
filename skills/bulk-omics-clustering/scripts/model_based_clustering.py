#!/usr/bin/env python3
"""Gaussian Mixture Model clustering (soft assignments).

GMM fits a mixture of k Gaussians via EM. Each sample gets a probability
of belonging to each cluster — useful when clusters overlap or you need
uncertainty quantification downstream.

Inputs (Python API):
    gmm_clustering(X, n_clusters, covariance_type='tied', random_state=42)
        -> (labels, fitted_model, probabilities)

Inputs (CLI):
    --input PATH                Data CSV.
    --n-clusters K
    --covariance-type TYPE      full | tied (default) | diag | spherical
    --random-state N            RNG seed (default 42).
    --output PATH               Optional CSV: sample_id, cluster_label, plus per-cluster probabilities.

Outputs:
    Labels (argmax of soft membership); fitted sklearn GaussianMixture; soft probabilities.

Example:
    python3 model_based_clustering.py --input X.csv --n-clusters 5 \\
        --covariance-type tied --output labels.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
    from sklearn.mixture import GaussianMixture
except ImportError:
    sys.exit("Install with: pip install numpy pandas scikit-learn")


def gmm_clustering(
    X:               np.ndarray,
    n_clusters:      int,
    covariance_type: str = "tied",
    random_state:    int = 42,
    n_init:          int = 5,
) -> tuple[np.ndarray, GaussianMixture, np.ndarray]:
    """Fit GMM. Returns (hard labels, model, soft probabilities)."""
    model = GaussianMixture(
        n_components    = n_clusters,
        covariance_type = covariance_type,
        random_state    = random_state,
        n_init          = n_init,
    )
    model.fit(X)
    probs  = model.predict_proba(X)
    labels = probs.argmax(axis=1)

    sizes  = np.bincount(labels, minlength=n_clusters)
    print(f"GMM: {n_clusters} clusters (covariance_type={covariance_type})")
    print(f"   cluster sizes: {dict(enumerate(sizes))}")
    print(f"   BIC: {model.bic(X):.3f}")
    return labels, model, probs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input",           required=True, type=Path)
    parser.add_argument("--n-clusters",      type=int, required=True)
    parser.add_argument("--covariance-type", default="tied",
                        choices=["full", "tied", "diag", "spherical"])
    parser.add_argument("--random-state",    type=int, default=42)
    parser.add_argument("--output",          type=Path, default=None)
    args = parser.parse_args()

    sep = "\t" if args.input.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(args.input, sep=sep, index_col=0)
    X   = df.to_numpy(dtype=float)

    labels, _, probs = gmm_clustering(
        X,
        n_clusters      = args.n_clusters,
        covariance_type = args.covariance_type,
        random_state    = args.random_state,
    )
    print(f"✓ GMM completed: {len(labels)} samples labeled")

    out = pd.DataFrame({"sample_id": df.index, "cluster_label": labels})
    for i in range(probs.shape[1]):
        out[f"prob_cluster_{i}"] = probs[:, i]
    if args.output is None:
        out.to_csv(sys.stdout, index=False)
    else:
        out.to_csv(args.output, index=False)
        print(f"✓ wrote labels + probabilities to {args.output}")


if __name__ == "__main__":
    main()
