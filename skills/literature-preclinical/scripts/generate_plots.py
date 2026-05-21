"""Four-panel frequency plots of preclinical extraction.

Inputs:
    --input PATH        experiment_extraction.csv
    --output-dir DIR    where PNG + SVG are written.

Outputs:
    <output_dir>/experiment_frequency_plots.png
    <output_dir>/experiment_frequency_plots.svg  (best effort)

Example:
    python generate_plots.py --input out/experiment_extraction.csv \
        --output-dir out/
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("Install pandas with: pip install pandas")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit("Install matplotlib with: pip install matplotlib")


def _topn_counter(values: list[str], top_n: int = 10) -> Counter:
    counter: Counter = Counter()
    for v in values:
        if not v or (isinstance(v, float) and pd.isna(v)):
            continue
        for term in str(v).split(";"):
            term = term.strip()
            if term:
                counter[term] += 1
    return Counter(dict(counter.most_common(top_n)))


def _barh(ax: "matplotlib.axes.Axes", counter: Counter, title: str,
          color: str = "#1B9E77") -> None:
    if not counter:
        ax.text(0.5, 0.5, "no data", ha="center", va="center",
                transform=ax.transAxes)
        ax.set_title(title)
        ax.set_xticks([])
        ax.set_yticks([])
        return
    terms = list(counter.keys())[::-1]
    vals = [counter[t] for t in terms]
    ax.barh(terms, vals, color=color)
    ax.set_xlabel("Papers")
    ax.set_title(title)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def generate_frequency_plots(
    extraction_csv: str | Path,
    output_dir: str | Path = "preclinical_results",
    top_n: int = 10,
) -> Path:
    """Render the four-panel frequency figure."""
    df = pd.read_csv(extraction_csv).fillna("")

    cell_lines    = _topn_counter(df["cell_lines"].tolist(), top_n)
    animal_models = _topn_counter(df["animal_models"].tolist(), top_n)
    assays        = _topn_counter(df["assay_categories"].tolist(), top_n)
    endpoints     = _topn_counter(df["endpoint_categories"].tolist(), top_n)

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), dpi=300)
    _barh(axes[0, 0], cell_lines, "Cell lines",     "#1B9E77")
    _barh(axes[0, 1], animal_models, "Animal models", "#D95F02")
    _barh(axes[1, 0], assays, "Assay categories",   "#7570B3")
    _barh(axes[1, 1], endpoints, "In vivo endpoints", "#E7298A")
    fig.suptitle("Preclinical extraction — top categories",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.97))

    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    png = out / "experiment_frequency_plots.png"
    fig.savefig(png, dpi=300, bbox_inches="tight")
    print(f"   saved: {png}")

    svg = out / "experiment_frequency_plots.svg"
    try:
        fig.savefig(svg, bbox_inches="tight")
        print(f"   saved: {svg}")
    except (RuntimeError, ValueError) as e:
        print(f"   (SVG export failed: {e})")
    plt.close(fig)
    print(f"✓ All plots generated successfully: {png}")
    return png


def main() -> None:
    parser = argparse.ArgumentParser(description="Frequency plots for extractions.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="preclinical_results")
    parser.add_argument("--top-n", type=int, default=10)
    args = parser.parse_args()

    generate_frequency_plots(args.input, args.output_dir, top_n=args.top_n)


if __name__ == "__main__":
    main()
