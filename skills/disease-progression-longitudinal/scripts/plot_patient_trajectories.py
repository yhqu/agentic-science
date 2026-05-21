"""Patient-level trajectory plots.

Three helpers — overlaid trajectories, pseudotime distribution, pseudotime vs.
real time. All write PNG and SVG.
"""

from __future__ import annotations

import os
import sys
from typing import Optional

try:
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    import seaborn as sns
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy matplotlib seaborn")


def _save(fig: "plt.Figure", base_path: str,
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


def plot_trajectories(metadata: pd.DataFrame,
                      output_file: str,
                      pseudotime_column: str = "pseudotime",
                      patient_column: str = "patient_id",
                      time_column: str = "timepoint",
                      color_column: Optional[str] = None) -> None:
    """Patient-level pseudotime trajectories vs. real time."""
    fig, ax = plt.subplots()
    palette = sns.color_palette("husl",
                                  n_colors=metadata[patient_column].nunique())
    if color_column is not None and color_column in metadata.columns:
        groups = metadata.groupby(color_column)
        for (label, sub), color in zip(groups, palette):
            for _, pat in sub.groupby(patient_column):
                pat = pat.sort_values(time_column)
                ax.plot(pat[time_column], pat[pseudotime_column],
                        marker="o", color=color, alpha=0.6, label=str(label))
        handles, labels = ax.get_legend_handles_labels()
        ax.legend(dict(zip(labels, handles)).values(),
                  dict(zip(labels, handles)).keys(),
                  loc="best", fontsize=8)
    else:
        for color, (_, sub) in zip(palette, metadata.groupby(patient_column)):
            sub = sub.sort_values(time_column)
            ax.plot(sub[time_column], sub[pseudotime_column],
                    marker="o", color=color, alpha=0.6)
    ax.set_xlabel("Time")
    ax.set_ylabel("Pseudotime")
    ax.set_title("Per-patient trajectories")
    _save(fig, output_file)


def plot_pseudotime_distribution(metadata: pd.DataFrame,
                                  output_file: str,
                                  pseudotime_column: str = "pseudotime",
                                  group_column: Optional[str] = None) -> None:
    """Histogram (or violin) of pseudotime, optionally split by a group."""
    fig, ax = plt.subplots()
    if group_column is not None and group_column in metadata.columns:
        sns.violinplot(data=metadata, x=group_column, y=pseudotime_column, ax=ax)
        ax.set_title(f"Pseudotime distribution by {group_column}")
    else:
        sns.histplot(metadata[pseudotime_column], kde=True, ax=ax,
                     color="#2E86C1")
        ax.set_title("Pseudotime distribution")
    ax.set_xlabel(pseudotime_column)
    _save(fig, output_file)


def plot_pseudotime_vs_time(metadata: pd.DataFrame,
                            output_file: str,
                            pseudotime_column: str = "pseudotime",
                            time_column: str = "timepoint",
                            color_column: Optional[str] = None) -> None:
    """Scatter of pseudotime vs. actual time with optional linear fit overlay."""
    fig, ax = plt.subplots()
    if color_column is not None and color_column in metadata.columns:
        sns.scatterplot(data=metadata, x=time_column, y=pseudotime_column,
                        hue=color_column, ax=ax, alpha=0.7)
    else:
        ax.scatter(metadata[time_column], metadata[pseudotime_column],
                   alpha=0.7, color="#2E86C1")

    valid = metadata[[time_column, pseudotime_column]].dropna()
    if len(valid) >= 2 and valid[time_column].nunique() > 1:
        slope, intercept = np.polyfit(valid[time_column], valid[pseudotime_column], 1)
        xs = np.linspace(valid[time_column].min(), valid[time_column].max(), 50)
        ax.plot(xs, slope * xs + intercept, color="#E74C3C", linewidth=2,
                label="linear fit")
        ax.legend()
    ax.set_xlabel(time_column)
    ax.set_ylabel(pseudotime_column)
    ax.set_title("Pseudotime vs. actual time")
    _save(fig, output_file)


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--out-dir", default="trajectory_results")
    parser.add_argument("--pseudotime-column", default="pseudotime")
    parser.add_argument("--patient-column", default="patient_id")
    parser.add_argument("--time-column", default="timepoint")
    args = parser.parse_args()

    metadata = pd.read_csv(args.metadata)
    os.makedirs(args.out_dir, exist_ok=True)
    plot_trajectories(metadata,
                      os.path.join(args.out_dir, "patient_progression"),
                      pseudotime_column=args.pseudotime_column,
                      patient_column=args.patient_column,
                      time_column=args.time_column)
    plot_pseudotime_distribution(metadata,
                                  os.path.join(args.out_dir, "pseudotime_distribution"),
                                  pseudotime_column=args.pseudotime_column)
    plot_pseudotime_vs_time(metadata,
                            os.path.join(args.out_dir, "pseudotime_vs_time"),
                            pseudotime_column=args.pseudotime_column,
                            time_column=args.time_column)
    print(f"okay wrote 3 plot pairs to {args.out_dir}")


if __name__ == "__main__":
    main()
