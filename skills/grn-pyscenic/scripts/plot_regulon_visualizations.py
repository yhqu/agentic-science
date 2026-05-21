"""Plots for the pySCENIC output: top-regulon heatmap, TF-target network, UMAPs.

Each plot is saved as PNG (always) and SVG (best-effort, falls back silently
to PNG-only if the matplotlib SVG backend is unavailable).

Example:
    python plot_regulon_visualizations.py --aucell aucell_matrix.csv \\
        --regulons regulons.pkl --adata adata.h5ad --out-dir plots/
"""

from __future__ import annotations

import argparse
import os
import pickle
import sys
from typing import Iterable, List, Optional

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import networkx as nx
    import numpy as np
    import pandas as pd
    import seaborn as sns
    import scanpy as sc
    import anndata as ad
except ImportError:
    sys.exit("Install with: pip install matplotlib seaborn networkx scanpy pandas numpy")

sns.set_style("ticks")


def _save(fig, base: str, dpi: int = 200) -> None:
    parent = os.path.dirname(base)
    if parent:
        os.makedirs(parent, exist_ok=True)
    png = f"{base}.png"
    fig.savefig(png, dpi=dpi, bbox_inches="tight", facecolor="white")
    print(f"  → {png}")
    try:
        svg = f"{base}.svg"
        fig.savefig(svg, format="svg", bbox_inches="tight", facecolor="white")
        print(f"  → {svg}")
    except Exception:
        print("  (SVG export unavailable; PNG saved)")
    plt.close(fig)


def plot_regulon_heatmap(
    auc_matrix: "pd.DataFrame",
    top_n: int = 20,
    output_path: str = "regulon_heatmap",
) -> None:
    """Top-N regulons by variance, z-scored, rows = regulons."""
    var_per_reg = auc_matrix.var().sort_values(ascending=False)
    top = var_per_reg.head(top_n).index
    m = auc_matrix[top].T
    z = m.sub(m.mean(axis=1), axis=0).div(m.std(axis=1).replace(0, 1), axis=0)

    fig, ax = plt.subplots(figsize=(max(8, 0.04 * z.shape[1]), max(4, 0.3 * z.shape[0])))
    sns.heatmap(z, cmap="RdBu_r", center=0, vmin=-2, vmax=2,
                ax=ax, xticklabels=False,
                cbar_kws={"label": "z(AUC)"})
    ax.set_xlabel("Cells")
    ax.set_ylabel("Regulon")
    ax.set_title(f"Top {top_n} most variable regulons")
    plt.tight_layout()
    _save(fig, output_path)


def plot_regulon_network(
    regulons,
    auc_summary: "pd.DataFrame",
    top_n: int = 10,
    max_targets_per_tf: int = 25,
    output_path: str = "regulon_network",
) -> None:
    """Network plot of the top-N regulons' TF → target edges."""
    if isinstance(auc_summary, pd.DataFrame):
        names = list(auc_summary.head(top_n)["regulon"])
    else:
        names = list(auc_summary)[:top_n]
    selected = [r for r in regulons if r.name in set(names)][:top_n]
    if not selected:
        print("  no regulons to plot")
        return

    G = nx.DiGraph()
    for reg in selected:
        targets = sorted(reg.gene2weight.items(), key=lambda kv: -kv[1])[:max_targets_per_tf]
        for tgt, weight in targets:
            G.add_edge(reg.transcription_factor, tgt, weight=float(weight))

    fig, ax = plt.subplots(figsize=(12, 10))
    pos = nx.spring_layout(G, k=0.7, iterations=80, seed=0)
    tfs = {r.transcription_factor for r in selected}
    node_colors = ["firebrick" if n in tfs else "lightgray" for n in G.nodes]
    node_sizes  = [600 if n in tfs else 80 for n in G.nodes]

    nx.draw_networkx_nodes(G, pos, node_color=node_colors, node_size=node_sizes,
                           ax=ax, edgecolors="white", linewidths=0.5)
    nx.draw_networkx_edges(G, pos, edge_color="lightsteelblue", alpha=0.6,
                           arrows=False, ax=ax)
    tf_labels = {n: n for n in G.nodes if n in tfs}
    nx.draw_networkx_labels(G, pos, labels=tf_labels, font_size=10,
                            font_weight="bold", ax=ax)
    ax.set_title(f"Top {top_n} regulons — TF (red) → top targets")
    ax.axis("off")
    plt.tight_layout()
    _save(fig, output_path)


def plot_regulon_umaps(
    adata: "ad.AnnData",
    auc_matrix: "pd.DataFrame",
    top_n: int = 9,
    output_path: str = "regulon_umaps",
) -> None:
    """Per-regulon UMAP-colouring grid (3×3 by default)."""
    if "X_umap" not in adata.obsm:
        print("  computing UMAP on expression-PCs (none precomputed)")
        sc.pp.pca(adata, n_comps=50)
        sc.pp.neighbors(adata)
        sc.tl.umap(adata)

    var_per_reg = auc_matrix.var().sort_values(ascending=False)
    regs = list(var_per_reg.head(top_n).index)
    if not regs:
        print("  no regulons to plot")
        return

    n_cols = 3
    n_rows = int(np.ceil(len(regs) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(4 * n_cols, 4 * n_rows))
    axes = np.array(axes).reshape(-1)
    common = auc_matrix.index.intersection(adata.obs_names)
    ump = adata[common, :].obsm["X_umap"]

    for ax, reg in zip(axes, regs):
        vals = auc_matrix.loc[common, reg].values
        sc_ = ax.scatter(ump[:, 0], ump[:, 1], c=vals, s=4, cmap="viridis",
                        edgecolors="none")
        ax.set_title(reg, fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
        plt.colorbar(sc_, ax=ax, shrink=0.7, label="AUC")
    for ax in axes[len(regs):]:
        ax.axis("off")
    fig.suptitle(f"Top {top_n} regulons on UMAP", y=1.0)
    plt.tight_layout()
    _save(fig, output_path)


def generate_all_visualizations(
    auc_matrix: "pd.DataFrame",
    regulons,
    adata: Optional["ad.AnnData"] = None,
    top_n: int = 20,
    output_dir: str = "plots",
) -> None:
    """Wrapper that produces heatmap, network, and UMAP panel."""
    os.makedirs(output_dir, exist_ok=True)
    print(f"Writing plots into {output_dir}")

    print("[1/3] regulon heatmap")
    plot_regulon_heatmap(auc_matrix, top_n=top_n,
                         output_path=os.path.join(output_dir, "regulon_heatmap"))

    print("[2/3] regulon network")
    summary = pd.DataFrame({"regulon": auc_matrix.columns,
                            "mean_activity": auc_matrix.mean().values}) \
        .sort_values("mean_activity", ascending=False)
    plot_regulon_network(regulons, summary, top_n=min(10, top_n),
                         output_path=os.path.join(output_dir, "regulon_network"))

    if adata is not None:
        print("[3/3] per-regulon UMAPs")
        plot_regulon_umaps(adata, auc_matrix, top_n=9,
                           output_path=os.path.join(output_dir, "regulon_umaps"))
    print("✓ All visualizations generated successfully!")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--aucell", required=True)
    parser.add_argument("--regulons", required=True, help="regulons.pkl")
    parser.add_argument("--adata", default=None)
    parser.add_argument("--top-n", type=int, default=20)
    parser.add_argument("--out-dir", default="plots")
    args = parser.parse_args()

    auc = pd.read_parquet(args.aucell) if args.aucell.endswith(".parquet") \
        else pd.read_csv(args.aucell, index_col=0)
    with open(args.regulons, "rb") as f:
        regulons = pickle.load(f)
    adata = sc.read_h5ad(args.adata) if args.adata else None
    generate_all_visualizations(auc, regulons, adata=adata,
                                top_n=args.top_n, output_dir=args.out_dir)


if __name__ == "__main__":
    main()
