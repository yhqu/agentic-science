"""Generate the 6-panel landscape overview and 4-panel supplementary figure.

Both figures are saved as PNG and SVG. Pure matplotlib + seaborn so the only
hard dependency beyond pandas/numpy is matplotlib. plotnine is optional and
only used as a fallback if matplotlib is missing.
"""

from __future__ import annotations

import os
import sys
from typing import Any, Dict, Optional

try:
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    import seaborn as sns
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy matplotlib seaborn")

try:
    from .disease_config import (auto_assign_colors, get_disease_name,
                                  get_disease_short)
except ImportError:
    from disease_config import (auto_assign_colors, get_disease_name,
                                 get_disease_short)


def generate_landscape_plots(trials_df: pd.DataFrame,
                             output_dir: str = "landscape_results",
                             highlight_mechanism: Optional[str] = None,
                             highlight_sponsor: Optional[str] = None,
                             config: Optional[Dict[str, Any]] = None) -> None:
    """Produce landscape_overview.* and landscape_supplementary.* under output_dir.

    Args:
        trials_df: DataFrame returned by compile_trials.
        output_dir: directory to write the PNG/SVG into (created if missing).
        highlight_mechanism: bold this mechanism in the panels that support it.
        highlight_sponsor: bold this sponsor in the panels that support it.
        config: optional disease config (drives colours and titles).
    """
    os.makedirs(output_dir, exist_ok=True)

    disease_short = get_disease_short(config, "")
    disease_name = get_disease_name(config, "Clinical Trial")

    fig, axes = plt.subplots(2, 3, figsize=(18, 11))
    palette = auto_assign_colors(trials_df["mechanism"].unique().tolist(),
                                 config=config)

    _panel_mech_phase_heatmap(axes[0, 0], trials_df, palette,
                              highlight_mechanism)
    _panel_top_sponsors(axes[0, 1], trials_df, highlight_sponsor)
    _panel_phase_stacked(axes[0, 2], trials_df, palette)
    _panel_mechanism_counts(axes[1, 0], trials_df, palette, highlight_mechanism)
    _panel_timeline(axes[1, 1], trials_df, palette)
    _panel_sponsor_type(axes[1, 2], trials_df)

    fig.suptitle(f"{disease_name} clinical trial landscape ({disease_short})"
                 if disease_short else f"{disease_name} clinical trial landscape",
                 fontsize=16, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))

    overview_base = os.path.join(output_dir, "landscape_overview")
    _save_fig(fig, overview_base)

    fig2, axes2 = plt.subplots(2, 2, figsize=(16, 10))
    _panel_top_countries(axes2[0, 0], trials_df)
    _panel_design_by_phase(axes2[0, 1], trials_df)
    _panel_enrollment_distribution(axes2[1, 0], trials_df)
    _panel_phase_funnel(axes2[1, 1], trials_df)
    fig2.suptitle("Supplementary panels", fontsize=14, fontweight="bold")
    fig2.tight_layout(rect=(0, 0, 1, 0.96))
    supp_base = os.path.join(output_dir, "landscape_supplementary")
    _save_fig(fig2, supp_base)

    print("okay All landscape visualizations generated successfully!")


# ---------- panels ----------

def _panel_mech_phase_heatmap(ax, df: pd.DataFrame, palette: Dict[str, str],
                              highlight_mechanism: Optional[str]) -> None:
    pivot = pd.crosstab(df["mechanism"], df["phase_normalized"]).sort_index()
    pivot = pivot.reindex(sorted(pivot.index, reverse=True))
    sns.heatmap(pivot, annot=True, fmt="d", cmap="Blues", ax=ax,
                cbar_kws={"label": "trials"})
    ax.set_title("Mechanism x phase")
    ax.set_xlabel("phase")
    ax.set_ylabel("mechanism")
    if highlight_mechanism and highlight_mechanism in pivot.index:
        idx = list(pivot.index).index(highlight_mechanism)
        ax.add_patch(plt.Rectangle((0, idx), pivot.shape[1], 1,
                                   fill=False, edgecolor="#E74C3C", linewidth=2.5))


def _panel_top_sponsors(ax, df: pd.DataFrame,
                        highlight_sponsor: Optional[str]) -> None:
    counts = (df["sponsor_normalized"]
                .value_counts().head(15).iloc[::-1])
    colors = ["#E74C3C" if name == highlight_sponsor else "#34495E"
              for name in counts.index]
    ax.barh(counts.index, counts.values, color=colors)
    ax.set_title("Top 15 sponsors")
    ax.set_xlabel("trials")


def _panel_phase_stacked(ax, df: pd.DataFrame,
                         palette: Dict[str, str]) -> None:
    pivot = pd.crosstab(df["phase_normalized"], df["mechanism"]).fillna(0)
    pivot = pivot.reindex(["Phase 1", "Phase 1/2", "Phase 2",
                           "Phase 2/3", "Phase 3", "Phase 4", "N/A"]).dropna()
    bottom = np.zeros(len(pivot))
    for mech in pivot.columns:
        ax.bar(pivot.index, pivot[mech], bottom=bottom,
               color=palette.get(mech, "#7F8C8D"), label=mech)
        bottom = bottom + pivot[mech].values
    ax.set_title("Phase distribution by mechanism")
    ax.set_ylabel("trials")
    ax.legend(fontsize=6, ncol=2, loc="upper right")


def _panel_mechanism_counts(ax, df: pd.DataFrame,
                            palette: Dict[str, str],
                            highlight_mechanism: Optional[str]) -> None:
    counts = df["mechanism"].value_counts().head(15).iloc[::-1]
    colors = ["#E74C3C" if name == highlight_mechanism else palette.get(name, "#7F8C8D")
              for name in counts.index]
    ax.barh(counts.index, counts.values, color=colors)
    ax.set_title("Mechanism counts")
    ax.set_xlabel("trials")


def _panel_timeline(ax, df: pd.DataFrame,
                    palette: Dict[str, str]) -> None:
    sub = df.dropna(subset=["start_year"])
    if sub.empty:
        ax.text(0.5, 0.5, "No start-year data", ha="center", va="center")
        ax.set_axis_off()
        return
    pivot = pd.crosstab(sub["start_year"], sub["mechanism"])
    top_mechs = sub["mechanism"].value_counts().head(6).index
    pivot = pivot[top_mechs].sort_index()
    for mech in pivot.columns:
        ax.plot(pivot.index, pivot[mech], marker="o", linewidth=1.5,
                color=palette.get(mech, "#7F8C8D"), label=mech)
    ax.set_title("Trial starts by year")
    ax.set_xlabel("year")
    ax.set_ylabel("trials")
    ax.legend(fontsize=6, ncol=2, loc="upper left")


def _panel_sponsor_type(ax, df: pd.DataFrame) -> None:
    counts = df["sponsor_class"].fillna("UNKNOWN").value_counts()
    palette = {"INDUSTRY": "#3498DB", "NIH": "#E67E22", "OTHER": "#9B59B6",
                "FED": "#16A085", "OTHER_GOV": "#2C3E50",
                "NETWORK": "#7F8C8D", "INDIV": "#95A5A6", "UNKNOWN": "#BDC3C7"}
    colors = [palette.get(name, "#7F8C8D") for name in counts.index]
    ax.pie(counts.values, labels=counts.index, autopct="%1.0f%%",
           colors=colors, textprops={"fontsize": 9})
    ax.set_title("Sponsor type")


def _panel_top_countries(ax, df: pd.DataFrame) -> None:
    explode = (df["countries_str"].str.split("; ").explode().dropna()
                  .replace("", np.nan).dropna())
    counts = explode.value_counts().head(15).iloc[::-1]
    ax.barh(counts.index, counts.values, color="#3498DB")
    ax.set_title("Top 15 countries")
    ax.set_xlabel("trials")


def _panel_design_by_phase(ax, df: pd.DataFrame) -> None:
    pivot = pd.crosstab(df["phase_normalized"], df["study_design_category"]).fillna(0)
    pivot = pivot.reindex(["Phase 1", "Phase 1/2", "Phase 2",
                           "Phase 2/3", "Phase 3", "Phase 4"]).dropna()
    pivot.plot(kind="bar", stacked=True, ax=ax, colormap="tab10")
    ax.set_title("Study design by phase")
    ax.set_xlabel("phase")
    ax.set_ylabel("trials")
    ax.legend(fontsize=7, loc="upper right")


def _panel_enrollment_distribution(ax, df: pd.DataFrame) -> None:
    sub = df.dropna(subset=["enrollment_clean", "mechanism"])
    if sub.empty:
        ax.text(0.5, 0.5, "No enrollment data", ha="center", va="center")
        ax.set_axis_off()
        return
    top_mechs = sub["mechanism"].value_counts().head(8).index
    sub = sub[sub["mechanism"].isin(top_mechs)]
    sns.boxplot(data=sub, x="mechanism", y="enrollment_clean", ax=ax,
                showfliers=False, palette="muted")
    ax.set_yscale("log")
    ax.set_title("Enrollment by mechanism (log scale)")
    ax.set_xlabel("mechanism")
    ax.set_ylabel("enrollment")
    ax.tick_params(axis="x", rotation=30)


def _panel_phase_funnel(ax, df: pd.DataFrame) -> None:
    order = ["Phase 1", "Phase 1/2", "Phase 2", "Phase 2/3", "Phase 3", "Phase 4"]
    counts = df["phase_normalized"].value_counts().reindex(order, fill_value=0)
    ax.bar(counts.index, counts.values, color="#27AE60")
    ax.set_title("Phase transition funnel")
    ax.set_xlabel("phase")
    ax.set_ylabel("trials")


def _save_fig(fig: "plt.Figure", base_path: str, dpi: int = 300) -> None:
    fig.savefig(base_path + ".png", dpi=dpi, bbox_inches="tight")
    print(f"  saved {os.path.basename(base_path)}.png")
    try:
        fig.savefig(base_path + ".svg", bbox_inches="tight")
        print(f"  saved {os.path.basename(base_path)}.svg")
    except Exception:
        print("  (SVG export skipped)")
    plt.close(fig)


def main() -> None:
    print("generate_landscape_plots is a library module — import it from Python.")


if __name__ == "__main__":
    main()
