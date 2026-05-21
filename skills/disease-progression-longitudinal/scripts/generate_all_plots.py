"""Step 3 of the disease-progression workflow.

Generates the full plot suite (PCA, UMAP, trajectory heatmap, polynomial
trends, pseudotime-vs-stage, per-patient progression, seed-feature heatmap).
Each plot is saved as both PNG and SVG.
"""

from __future__ import annotations

import os
import sys
from typing import Dict, Optional

try:
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    import seaborn as sns
    from sklearn.decomposition import PCA
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy matplotlib seaborn scikit-learn")


def generate_all_plots(data: pd.DataFrame,
                       metadata: pd.DataFrame,
                       results: Dict,
                       output_dir: str = "trajectory_results") -> None:
    """Produce the full Python-side plot suite for a trajectory run.

    Args:
        data: features x samples DataFrame used for the analysis.
        metadata: sample metadata aligned to data columns.
        results: dict returned by `run_trajectory_analysis`.
        output_dir: directory to write plots into (created if missing).
    """
    print("\n=== Step 3: Generate Visualizations ===\n")
    os.makedirs(output_dir, exist_ok=True)

    pseudotime = pd.Series(results["pseudotime"]).reindex(data.columns)
    meta_with_pt = metadata.copy()
    pt_lookup = pseudotime.to_dict()
    meta_with_pt["pseudotime"] = meta_with_pt["sample_id"].map(pt_lookup)

    trajectory_features = results.get("trajectory_features")
    seed_features = results.get("seed_features", [])

    _plot_pca(data, meta_with_pt, os.path.join(output_dir, "patient_trajectories_pca"))
    _plot_umap(data, meta_with_pt, os.path.join(output_dir, "patient_trajectories_umap"))
    _plot_trajectory_heatmap(data, meta_with_pt, trajectory_features,
                             os.path.join(output_dir, "trajectory_heatmap"))
    _plot_feature_trends(data, meta_with_pt, trajectory_features,
                         os.path.join(output_dir, "trajectory_trends"))
    _plot_pseudotime_vs_stage(meta_with_pt,
                              os.path.join(output_dir, "pseudotime_vs_stage"))
    _plot_patient_progression(meta_with_pt,
                               os.path.join(output_dir, "patient_progression"))
    if seed_features:
        _plot_seed_heatmap(data, meta_with_pt, seed_features,
                           os.path.join(output_dir, "seed_feature_heatmap"))

    print("\n" + "=" * 50)
    print("okay All visualizations generated successfully!")
    print("=" * 50 + "\n")


def _save_plot(fig: "plt.Figure", base_path: str,
               width: float = 8, height: float = 6, dpi: int = 300) -> None:
    fig.set_size_inches(width, height)
    png_path = os.path.splitext(base_path)[0] + ".png"
    svg_path = os.path.splitext(base_path)[0] + ".svg"
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight")
    try:
        fig.savefig(svg_path, bbox_inches="tight")
    except Exception:
        pass
    plt.close(fig)
    print(f"  saved {os.path.basename(png_path)}")


def _plot_pca(data: pd.DataFrame, metadata: pd.DataFrame,
              output_file: str) -> None:
    pca = PCA(n_components=2, random_state=42)
    coords = pca.fit_transform(data.T.values)
    fig, ax = plt.subplots()
    sc = ax.scatter(coords[:, 0], coords[:, 1],
                    c=metadata["pseudotime"], cmap="viridis", s=40, alpha=0.85)
    for _, sub in metadata.groupby("patient_id"):
        order = sub.sort_values("timepoint")
        idx = [list(metadata["sample_id"]).index(s) for s in order["sample_id"]]
        ax.plot(coords[idx, 0], coords[idx, 1], color="lightgray", linewidth=0.7,
                alpha=0.6, zorder=0)
    fig.colorbar(sc, ax=ax, label="pseudotime")
    pve = pca.explained_variance_ratio_
    ax.set_xlabel(f"PC1 ({pve[0] * 100:.1f}%)")
    ax.set_ylabel(f"PC2 ({pve[1] * 100:.1f}%)")
    ax.set_title("PCA — pseudotime overlay")
    _save_plot(fig, output_file)


def _plot_umap(data: pd.DataFrame, metadata: pd.DataFrame,
               output_file: str) -> None:
    try:
        import umap
    except ImportError:
        print("  umap-learn not installed — skipping UMAP plot")
        return
    reducer = umap.UMAP(n_components=2, random_state=42)
    coords = reducer.fit_transform(data.T.values)
    fig, ax = plt.subplots()
    sc = ax.scatter(coords[:, 0], coords[:, 1],
                    c=metadata["pseudotime"], cmap="viridis", s=40, alpha=0.85)
    fig.colorbar(sc, ax=ax, label="pseudotime")
    ax.set_xlabel("UMAP-1")
    ax.set_ylabel("UMAP-2")
    ax.set_title("UMAP — pseudotime overlay")
    _save_plot(fig, output_file)


def _plot_trajectory_heatmap(data: pd.DataFrame,
                              metadata: pd.DataFrame,
                              trajectory_features: Optional[pd.DataFrame],
                              output_file: str,
                              max_features: int = 50) -> None:
    if trajectory_features is None or trajectory_features.empty:
        print("  no trajectory features — skipping heatmap")
        return
    top = trajectory_features.head(max_features)["feature"].tolist()
    sub = data.loc[[f for f in top if f in data.index]]
    order = metadata.sort_values("pseudotime")["sample_id"].tolist()
    sub = sub[order]
    sub = sub.subtract(sub.mean(axis=1), axis=0).divide(
        sub.std(axis=1).replace(0, 1), axis=0)
    fig, ax = plt.subplots()
    sns.heatmap(sub, cmap="RdBu_r", center=0, ax=ax, xticklabels=False,
                cbar_kws={"label": "z-score"})
    ax.set_title(f"Top {len(sub)} trajectory features (samples ordered by pseudotime)")
    ax.set_ylabel("feature")
    _save_plot(fig, output_file, width=12, height=max(6, 0.18 * len(sub)))


def _plot_feature_trends(data: pd.DataFrame,
                          metadata: pd.DataFrame,
                          trajectory_features: Optional[pd.DataFrame],
                          output_file: str,
                          n_features: int = 9) -> None:
    if trajectory_features is None or trajectory_features.empty:
        print("  no trajectory features — skipping trends")
        return
    top = trajectory_features.head(n_features)["feature"].tolist()
    ncols = 3
    nrows = int(np.ceil(len(top) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3 * nrows))
    axes = np.atleast_1d(axes).flatten()
    pt = metadata.set_index("sample_id")["pseudotime"]
    for ax, feature in zip(axes, top):
        if feature not in data.index:
            ax.axis("off")
            continue
        y = data.loc[feature]
        joint = pd.DataFrame({"pseudotime": pt.loc[y.index], "expression": y.values}).dropna()
        ax.scatter(joint["pseudotime"], joint["expression"],
                   alpha=0.6, color="#2E86C1", s=24)
        if len(joint) > 4:
            xs = np.linspace(joint["pseudotime"].min(), joint["pseudotime"].max(), 80)
            fit = np.poly1d(np.polyfit(joint["pseudotime"], joint["expression"], 2))
            ax.plot(xs, fit(xs), color="#E74C3C", linewidth=2)
        ax.set_title(feature, fontsize=10)
        ax.set_xlabel("pseudotime")
        ax.set_ylabel("expression")
    for ax in axes[len(top):]:
        ax.axis("off")
    fig.tight_layout()
    _save_plot(fig, output_file, width=4 * ncols, height=3 * nrows)


def _plot_pseudotime_vs_stage(metadata: pd.DataFrame,
                               output_file: str) -> None:
    stage_col = next((c for c in ("stage", "clinical_stage", "tumor_stage")
                      if c in metadata.columns), None)
    if stage_col is None:
        print("  no stage column in metadata — skipping pseudotime-vs-stage")
        return
    df = metadata[[stage_col, "pseudotime"]].dropna()
    fig, ax = plt.subplots()
    sns.boxplot(data=df, x=stage_col, y="pseudotime", ax=ax)
    sns.stripplot(data=df, x=stage_col, y="pseudotime", ax=ax,
                  color="black", size=3, alpha=0.6)
    ax.set_title(f"Pseudotime vs. {stage_col}")
    _save_plot(fig, output_file)


def _plot_patient_progression(metadata: pd.DataFrame,
                               output_file: str) -> None:
    fig, ax = plt.subplots()
    palette = sns.color_palette("husl", metadata["patient_id"].nunique())
    for color, (_, sub) in zip(palette, metadata.groupby("patient_id")):
        sub = sub.sort_values("timepoint")
        ax.plot(sub["timepoint"], sub["pseudotime"],
                marker="o", color=color, alpha=0.7)
    ax.set_xlabel("actual time")
    ax.set_ylabel("pseudotime")
    ax.set_title("Per-patient pseudotime trajectories")
    _save_plot(fig, output_file, width=9, height=6)


def _plot_seed_heatmap(data: pd.DataFrame,
                       metadata: pd.DataFrame,
                       seed_features: list,
                       output_file: str,
                       max_features: int = 40) -> None:
    present = [f for f in seed_features if f in data.index]
    if not present:
        return
    present = present[:max_features]
    sub = data.loc[present]
    order = metadata.sort_values("pseudotime")["sample_id"].tolist()
    sub = sub[order]
    sub = sub.subtract(sub.mean(axis=1), axis=0).divide(
        sub.std(axis=1).replace(0, 1), axis=0)
    fig, ax = plt.subplots()
    sns.heatmap(sub, cmap="RdBu_r", center=0, ax=ax, xticklabels=False,
                cbar_kws={"label": "z-score"})
    ax.set_title(f"TimeAx seed features (n={len(sub)})")
    ax.set_ylabel("feature")
    _save_plot(fig, output_file, width=11, height=max(5, 0.2 * len(sub)))


def main() -> None:
    print("generate_all_plots is a library module — import it from Python.")


if __name__ == "__main__":
    main()
