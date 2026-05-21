#!/usr/bin/env python3
"""Generate ALL-like synthetic data for testing clustering scripts in Python.

Inputs:
    --n-features N         Number of synthetic gene features (default 1000).
    --output PATH          Optional CSV to dump (rows = samples, columns = features).

Outputs:
    A dictionary returned from load_example_clustering_data() with:
        data:           ndarray, shape (128, n_features), z-scored.
        metadata:       DataFrame with sample_id, cell_type (B or T), bt_subtype.
        feature_names:  list of synthetic feature labels.
        sample_names:   list of sample IDs.
        true_labels:    ndarray, 0 for B, 1 for T (for ARI validation).

The function returns synthetic data that mimics the structure of the ALL
(Acute Lymphoblastic Leukemia) dataset (Chiaretti et al. 2004): 95 B-cell
and 33 T-cell samples. For the authentic dataset, see scripts/load_example_data.R.

Example:
    python3 load_example_data.py --n-features 1000 --output X.csv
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


def load_example_clustering_data(n_features: int = 1000,
                                 seed: int = 42) -> dict:
    """Synthetic ALL-like data with B-cell (95) and T-cell (33) subgroups."""
    rng = np.random.default_rng(seed)

    n_b, n_t = 95, 33
    n_total  = n_b + n_t

    b_data = rng.standard_normal((n_b, n_features)) + 0.5
    t_data = rng.standard_normal((n_t, n_features)) - 0.5
    data   = np.vstack([b_data, t_data])

    # z-score each feature
    means = data.mean(axis=0)
    stds  = data.std(axis=0) + 1e-12
    data  = (data - means) / stds

    sample_names = [f"ALL_{i:03d}" for i in range(n_total)]
    cell_type    = ["B"] * n_b + ["T"] * n_t
    bt_subtype   = [f"B{i%4+1}" for i in range(n_b)] + \
                   [f"T{i%2+1}" for i in range(n_t)]

    metadata = pd.DataFrame({
        "sample_id":  sample_names,
        "cell_type":  cell_type,
        "bt_subtype": bt_subtype,
    })

    feature_names = [f"feat_{i:05d}" for i in range(n_features)]
    true_labels   = np.array([0 if c == "B" else 1 for c in cell_type])

    print(f"✓ synthetic ALL-like data: {n_total} samples × {n_features} features  "
          f"(B={n_b}, T={n_t})")

    return {
        "data":          data,
        "metadata":      metadata,
        "feature_names": feature_names,
        "sample_names":  sample_names,
        "true_labels":   true_labels,
        "description":   f"Synthetic ALL-like ({n_total} samples, {n_features} features)",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--n-features", type=int, default=1000)
    parser.add_argument("--output", type=Path, default=None,
                        help="Optional CSV for the data matrix")
    args = parser.parse_args()

    ds = load_example_clustering_data(n_features=args.n_features)
    if args.output is not None:
        df = pd.DataFrame(ds["data"],
                          index   = ds["sample_names"],
                          columns = ds["feature_names"])
        df.to_csv(args.output)
        print(f"✓ wrote data to {args.output}: {df.shape[0]} samples × {df.shape[1]} features")


if __name__ == "__main__":
    main()
