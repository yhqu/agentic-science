#!/usr/bin/env python3
"""Generate the standard clustering visualization set.

Plots:
    - PCA scatter colored by cluster
    - UMAP scatter colored by cluster (if umap-learn available)
    - Per-sample silhouette plot
    - Cluster size barplot
    - Optional dendrogram (when given a linkage matrix)

Inputs (Python API):
    plot_all_results(X, X_pca, labels, sample_names, feature_names, output_dir, ...)

Inputs (CLI):
    --data PATH       Data CSV.
    --labels PATH     Cluster labels CSV.
    --output-dir PATH Output directory.
    --umap            Also produce a UMAP plot.

Outputs:
    PNG files in output_dir; printed messages naming each.

Example:
    python3 plot_clustering_results.py --data X.csv --labels labels.csv \\
        --output-dir figures --umap
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
    import matplotlib.pyplot as plt
    from sklearn.metrics    import silhouette_samples
    from sklearn.decomposition import PCA
except ImportError:
    sys.exit("Install with: pip install numpy pandas matplotlib scikit-learn")


def plot_pca_with_clusters(
    X:       np.ndarray,
    labels:  np.ndarray,
    output_path: Path | str,
    sample_names: list[str] | None = None,
) -> None:
    pca   = PCA(n_components=2, random_state=42)
    X_pca = pca.fit_transform(X)
    fig, ax = plt.subplots(figsize=(8, 6))
    unique = sorted(int(c) for c in np.unique(labels))
    for c in unique:
        mask = labels == c
        ax.scatter(X_pca[mask, 0], X_pca[mask, 1],
                   s=30, alpha=0.7, label=f"cluster {c}" if c >= 0 else "noise")
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%})")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%})")
    ax.set_title("PCA colored by cluster")
    ax.legend(loc="best", fontsize=8)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close(fig)
    print(f"   wrote {output_path}")


def plot_silhouette(X: np.ndarray, labels: np.ndarray,
                    output_path: Path | str) -> None:
    mask = labels >= 0
    vals = silhouette_samples(X[mask], labels[mask])
    order = np.lexsort((-vals, labels[mask]))
    sorted_vals = vals[order]
    sorted_lbl  = labels[mask][order]

    fig, ax = plt.subplots(figsize=(8, 6))
    y = 0
    unique = sorted(int(c) for c in np.unique(sorted_lbl))
    for c in unique:
        ys = sorted_vals[sorted_lbl == c]
        ax.barh(range(y, y + len(ys)), ys, height=1.0, label=f"cluster {c}")
        y += len(ys)
    ax.axvline(vals.mean(), linestyle="--", color="black",
               label=f"mean = {vals.mean():.3f}")
    ax.set_xlabel("silhouette coefficient")
    ax.set_ylabel("sample (sorted by cluster, descending silhouette)")
    ax.set_title("Per-sample silhouette plot")
    ax.legend(loc="lower right", fontsize=8)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close(fig)
    print(f"   wrote {output_path}  (mean silhouette = {vals.mean():.3f})")


def plot_cluster_sizes(labels: np.ndarray, output_path: Path | str) -> None:
    fig, ax = plt.subplots(figsize=(6, 4))
    unique, counts = np.unique(labels, return_counts=True)
    ax.bar([str(c) for c in unique], counts)
    ax.set_xlabel("cluster")
    ax.set_ylabel("# samples")
    ax.set_title("Cluster sizes")
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close(fig)
    print(f"   wrote {output_path}")


def plot_umap_with_clusters(X: np.ndarray, labels: np.ndarray,
                            output_path: Path | str) -> None:
    try:
        import umap
    except ImportError:
        print("   umap-learn not installed; skipping UMAP plot")
        return
    reducer = umap.UMAP(n_components=2, random_state=42)
    Y = reducer.fit_transform(X)
    fig, ax = plt.subplots(figsize=(8, 6))
    for c in sorted(int(x) for x in np.unique(labels)):
        mask = labels == c
        ax.scatter(Y[mask, 0], Y[mask, 1], s=30, alpha=0.7,
                   label=f"cluster {c}" if c >= 0 else "noise")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title("UMAP colored by cluster")
    ax.legend(loc="best", fontsize=8)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close(fig)
    print(f"   wrote {output_path}")


def plot_all_results(
    X:             np.ndarray,
    X_pca:         np.ndarray | None,
    labels:        np.ndarray,
    sample_names:  list[str],
    feature_names: list[str],
    output_dir:    Path | str,
    do_umap:       bool = False,
) -> None:
    """Run the full plotting suite."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    print(f"writing plots to {out}/")
    plot_pca_with_clusters(X if X_pca is None else X_pca, labels,
                           out / "pca_clusters.png", sample_names=sample_names)
    plot_silhouette       (X if X_pca is None else X_pca, labels,
                           out / "silhouette.png")
    plot_cluster_sizes    (labels, out / "cluster_sizes.png")
    if do_umap:
        plot_umap_with_clusters(X if X_pca is None else X_pca, labels,
                                out / "umap_clusters.png")
    print(f"✓ all plots written to {out}/")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data",       required=True, type=Path)
    parser.add_argument("--labels",     required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--umap",       action="store_true")
    args = parser.parse_args()

    sep = "\t" if args.data.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df_data = pd.read_csv(args.data, sep=sep, index_col=0)
    df_lab  = pd.read_csv(args.labels).set_index("sample_id").reindex(df_data.index)

    plot_all_results(
        X             = df_data.to_numpy(dtype=float),
        X_pca         = None,
        labels        = df_lab["cluster_label"].to_numpy(dtype=int),
        sample_names  = list(df_data.index.astype(str)),
        feature_names = list(df_data.columns),
        output_dir    = args.output_dir,
        do_umap       = args.umap,
    )


if __name__ == "__main__":
    main()
