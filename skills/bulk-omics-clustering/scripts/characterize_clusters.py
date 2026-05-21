#!/usr/bin/env python3
"""Identify features that distinguish each cluster from the rest.

Runs one-vs-rest Kruskal-Wallis (non-parametric ANOVA equivalent) per
feature, ranks by p-value with Benjamini-Hochberg correction, and
returns the top N features per cluster.

Inputs (Python API):
    top_features_per_cluster(X, labels, feature_names, top_n=25)
        -> dict cluster_id -> DataFrame of top features

Inputs (CLI):
    --data PATH        Data CSV (rows = samples, columns = features).
    --labels PATH      Cluster labels CSV (sample_id, cluster_label).
    --top-n N          Features per cluster (default 25).
    --output PATH      Optional CSV with cluster, feature, stat, padj.

Outputs:
    Top features per cluster as a long-format CSV.

Example:
    python3 characterize_clusters.py --data X.csv --labels labels.csv \\
        --top-n 25 --output top_features.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
    from scipy.stats import kruskal
except ImportError:
    sys.exit("Install with: pip install numpy pandas scipy")


def _bh_adjust(pvals: np.ndarray) -> np.ndarray:
    n     = len(pvals)
    order = np.argsort(pvals)
    ranks = np.empty_like(order); ranks[order] = np.arange(n)
    adj   = pvals * n / (ranks + 1)
    # Monotonicity sweep
    sorted_adj = np.minimum.accumulate(adj[order[::-1]])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(sorted_adj, 1.0)
    return out


def top_features_per_cluster(
    X: np.ndarray,
    labels: np.ndarray,
    feature_names: list[str],
    top_n: int = 25,
) -> dict[int, pd.DataFrame]:
    """For each cluster, return the top top_n features by one-vs-rest p-value."""
    unique = sorted(int(c) for c in np.unique(labels) if c >= 0)
    if len(unique) < 2:
        raise ValueError("Need at least two clusters to characterize")

    n_features = X.shape[1]
    result: dict[int, pd.DataFrame] = {}

    for c in unique:
        in_cluster  = X[labels == c]
        out_cluster = X[labels != c]
        if in_cluster.shape[0] < 2 or out_cluster.shape[0] < 2:
            print(f"warning: cluster {c} too small to test", file=sys.stderr)
            continue

        stats, pvals = [], []
        for j in range(n_features):
            stat, p = kruskal(in_cluster[:, j], out_cluster[:, j])
            stats.append(stat)
            pvals.append(p)
        stats = np.asarray(stats)
        pvals = np.asarray(pvals)
        padj  = _bh_adjust(pvals)

        mean_in  = in_cluster.mean(axis=0)
        mean_out = out_cluster.mean(axis=0)
        df = pd.DataFrame({
            "feature":  feature_names,
            "stat":     stats,
            "pvalue":   pvals,
            "padj":     padj,
            "mean_in_cluster":  mean_in,
            "mean_other":       mean_out,
            "mean_diff":        mean_in - mean_out,
        }).sort_values("padj")

        result[c] = df.head(top_n).reset_index(drop=True)
        print(f"cluster {c}: top feature = {result[c]['feature'].iloc[0]}, "
              f"padj = {result[c]['padj'].iloc[0]:.3e}")

    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data",   required=True, type=Path)
    parser.add_argument("--labels", required=True, type=Path)
    parser.add_argument("--top-n",  type=int, default=25)
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args()

    sep = "\t" if args.data.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df_data = pd.read_csv(args.data, sep=sep, index_col=0)
    df_lab  = pd.read_csv(args.labels).set_index("sample_id").reindex(df_data.index)
    X      = df_data.to_numpy(dtype=float)
    labels = df_lab["cluster_label"].to_numpy(dtype=int)

    out = top_features_per_cluster(X, labels, list(df_data.columns), top_n=args.top_n)
    long_rows = []
    for c, df in out.items():
        df = df.copy()
        df.insert(0, "cluster", c)
        long_rows.append(df)
    long_df = pd.concat(long_rows, ignore_index=True)

    print(f"✓ characterized {len(out)} clusters: {len(long_df)} feature-rows total")
    if args.output is None:
        long_df.to_csv(sys.stdout, index=False)
    else:
        long_df.to_csv(args.output, index=False)
        print(f"✓ wrote top features to {args.output}")


if __name__ == "__main__":
    main()
