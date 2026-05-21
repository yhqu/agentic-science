"""Four standard plots for an upstream-regulator analysis.

- ``top_regulators``: bar chart of top TFs by regulatory score
- ``target_overlap``: stacked bars of bound-target up/down/unchanged counts
- ``evidence_scatter``: ChIP enrichment vs Fisher significance scatter
- ``heatmap``: TFs × evidence-axis clustermap

Each plot saves PNG (always) and SVG (best-effort).

Example:
    python generate_all_plots.py --results regulator_results/analysis_object.pkl \\
        --out-dir regulator_results
"""

from __future__ import annotations

import argparse
import os
import pickle
import sys
from typing import Optional

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import seaborn as sns
except ImportError:
    sys.exit("Install with: pip install matplotlib seaborn pandas numpy")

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


def _top_regulators(scores: "pd.DataFrame", out_path: str, top_n: int = 20) -> None:
    if scores.empty:
        return
    top = scores.head(top_n).iloc[::-1]
    dir_palette = {"activator": "#d62728", "repressor": "#1f77b4", "mixed": "#7f7f7f"}
    colors = [dir_palette.get(d, "#7f7f7f") for d in top["direction"]]

    fig, ax = plt.subplots(figsize=(9, max(4, 0.35 * len(top))))
    ax.barh(top["tf"], top["regulatory_score"], color=colors, edgecolor="white")
    for label, score, dirn in zip(top["tf"], top["regulatory_score"], top["direction"]):
        ax.text(score, label, f"  {dirn[:3]}", va="center", fontsize=8, color="dimgray")
    ax.set_xlabel("Regulatory score")
    ax.set_title("Top upstream regulators by combined evidence")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in dir_palette.values()]
    ax.legend(handles, list(dir_palette.keys()), loc="lower right", fontsize=9, frameon=False)
    plt.tight_layout()
    _save(fig, out_path)


def _target_overlap(scores: "pd.DataFrame", out_path: str, top_n: int = 20) -> None:
    if scores.empty:
        return
    top = scores.head(top_n).iloc[::-1]
    fig, ax = plt.subplots(figsize=(9, max(4, 0.35 * len(top))))
    up = top["n_targets_de_up"].values
    dn = top["n_targets_de_down"].values
    other = (top["n_targets_in_background"] - up - dn).clip(lower=0).values
    y = np.arange(len(top))
    ax.barh(y, up, color="#d62728", label="DE up")
    ax.barh(y, dn, left=up, color="#1f77b4", label="DE down")
    ax.barh(y, other, left=up + dn, color="#dcdcdc", label="not DE")
    ax.set_yticks(y); ax.set_yticklabels(top["tf"])
    ax.set_xlabel("Bound targets in background")
    ax.set_title("Per-TF target classification")
    ax.legend(loc="lower right", fontsize=9, frameon=False)
    plt.tight_layout()
    _save(fig, out_path)


def _evidence_scatter(scores: "pd.DataFrame", out_path: str) -> None:
    if scores.empty:
        return
    fig, ax = plt.subplots(figsize=(8, 7))
    x = -np.log10(scores["chip_best_qvalue"].clip(lower=1e-300))
    y = -np.log10(scores["fisher_pvalue"].clip(lower=1e-300))
    sizes = (scores["regulatory_score"].clip(lower=1) ** 0.5) * 6
    colors = {"activator": "#d62728", "repressor": "#1f77b4", "mixed": "#7f7f7f"}
    for d, color in colors.items():
        mask = scores["direction"] == d
        ax.scatter(x[mask], y[mask], s=sizes[mask], c=color, alpha=0.8,
                   edgecolors="white", linewidth=0.5, label=d)
    for _, r in scores.head(15).iterrows():
        ax.annotate(r["tf"], xy=(-np.log10(max(r["chip_best_qvalue"], 1e-300)),
                                  -np.log10(max(r["fisher_pvalue"], 1e-300))),
                    xytext=(4, 2), textcoords="offset points", fontsize=8)
    ax.set_xlabel("-log10 ChIP-Atlas q-value (binding enrichment)")
    ax.set_ylabel("-log10 Fisher p-value (target-DE overlap)")
    ax.set_title("Evidence per TF (bubble size ∝ regulatory score)")
    ax.legend(loc="lower right", fontsize=9, frameon=False)
    plt.tight_layout()
    _save(fig, out_path)


def _heatmap(scores: "pd.DataFrame", out_path: str, top_n: int = 20) -> None:
    if scores.empty:
        return
    top = scores.head(top_n).set_index("tf")
    cols = ["regulatory_score", "concordance", "pct_targets_de",
            "n_targets_de_total", "chip_best_fe"]
    cols = [c for c in cols if c in top.columns]
    m = top[cols].copy()
    z = (m - m.mean()) / m.std().replace(0, 1)
    g = sns.clustermap(
        z.fillna(0), cmap="RdBu_r", center=0, vmin=-2, vmax=2,
        figsize=(max(6, 0.6 * len(cols) + 4), max(5, 0.3 * len(top))),
        col_cluster=False, row_cluster=True,
        cbar_kws={"label": "z-score across TFs"},
    )
    g.fig.suptitle("Top TFs × evidence axes", y=1.02)
    _save(g.fig, out_path)


def generate_all_plots(results: dict, output_dir: str = "regulator_results") -> None:
    """Render all four plots into ``output_dir``."""
    os.makedirs(output_dir, exist_ok=True)
    scores = results.get("regulon_scores")
    if scores is None or len(scores) == 0:
        print("no scored TFs — nothing to plot")
        return

    print("[1/4] top regulators bar chart")
    _top_regulators(scores, os.path.join(output_dir, "upstream_regulators_top_regulators"))

    print("[2/4] target overlap stacked bars")
    _target_overlap(scores, os.path.join(output_dir, "upstream_regulators_target_overlap"))

    print("[3/4] evidence scatter")
    _evidence_scatter(scores, os.path.join(output_dir, "upstream_regulators_evidence_scatter"))

    print("[4/4] evidence heatmap")
    _heatmap(scores, os.path.join(output_dir, "upstream_regulators_heatmap"))

    print("✓ All visualizations generated successfully!")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", required=True, help="analysis_object.pkl")
    parser.add_argument("--out-dir", default="regulator_results")
    args = parser.parse_args()
    with open(args.results, "rb") as f:
        results = pickle.load(f)
    generate_all_plots(results, output_dir=args.out_dir)


if __name__ == "__main__":
    main()
