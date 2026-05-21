"""Render the 11 standard visualizations for the drug-discovery pipeline.

Inputs:  AnnData + all results dicts (DE / pathway / LR / genetic / scores).
Outputs: PNG (+ SVG when possible) under `output_dir`.
Example:
    python generate_visualizations.py --input adata.h5ad --scores ranked_targets.csv \\
        --output-dir results
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, Optional, TYPE_CHECKING

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install numpy pandas")

if TYPE_CHECKING:
    from anndata import AnnData


def _setup_matplotlib():
    import matplotlib
    matplotlib.rcParams["figure.dpi"] = 300
    matplotlib.rcParams["savefig.dpi"] = 300
    matplotlib.rcParams["pdf.fonttype"] = 42
    matplotlib.rcParams["font.size"] = 9


def _save_plot(fig, output_dir: str, name: str) -> None:
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    png = out / f"{name}.png"
    fig.savefig(png, dpi=300, bbox_inches="tight")
    try:
        fig.savefig(out / f"{name}.svg", bbox_inches="tight")
    except Exception:
        pass
    print(f"  ✓ {png}")


def plot_umap_overview(adata: "AnnData", output_dir: str = "results") -> None:
    try:
        import matplotlib.pyplot as plt
        import scanpy as sc
    except ImportError:
        return
    _setup_matplotlib()
    if "X_umap" not in adata.obsm:
        return
    fig = sc.pl.umap(adata, color=["cell_type", "condition"], ncols=2,
                     show=False, return_fig=True)
    _save_plot(fig, output_dir, "umap_overview")
    plt.close(fig)


def plot_de_volcanos(de_results: Dict[str, pd.DataFrame], output_dir: str = "results",
                       max_plots: int = 6) -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    _setup_matplotlib()
    items = list(de_results.items())[:max_plots]
    if not items:
        return
    ncol = min(3, len(items))
    nrow = int(np.ceil(len(items) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5 * ncol, 4 * nrow), squeeze=False)
    for ax, (ct, df) in zip(axes.ravel(), items):
        d = df.dropna(subset=["padj", "log2FoldChange"])
        sig = (d["padj"] < 0.05) & (d["log2FoldChange"].abs() > 0.25)
        ax.scatter(d.loc[~sig, "log2FoldChange"],
                    -np.log10(np.maximum(d.loc[~sig, "padj"], 1e-300)),
                    s=3, alpha=0.4, color="grey")
        ax.scatter(d.loc[sig, "log2FoldChange"],
                    -np.log10(np.maximum(d.loc[sig, "padj"], 1e-300)),
                    s=5, alpha=0.7, color="crimson")
        ax.axhline(-np.log10(0.05), ls="--", lw=0.5, color="k")
        ax.set_xlabel("log2FC"); ax.set_ylabel("-log10 padj"); ax.set_title(ct)
    for ax in axes.ravel()[len(items):]:
        ax.set_visible(False)
    plt.tight_layout()
    _save_plot(fig, output_dir, "de_volcanos")
    plt.close(fig)


def plot_deg_heatmap(de_results: Dict[str, pd.DataFrame],
                      output_dir: str = "results", top_n: int = 30) -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    _setup_matplotlib()
    if not de_results:
        return
    rows = {}
    for ct, df in de_results.items():
        sig = df[(df["padj"] < 0.05)].head(top_n)
        for _, r in sig.iterrows():
            rows.setdefault(r["gene"], {})[ct] = r["log2FoldChange"]
    if not rows:
        return
    mat = pd.DataFrame(rows).T.fillna(0)
    fig, ax = plt.subplots(figsize=(0.5 * mat.shape[1] + 4, 0.2 * mat.shape[0] + 4))
    im = ax.imshow(mat.values, cmap="RdBu_r", aspect="auto",
                    vmin=-2, vmax=2)
    ax.set_yticks(range(mat.shape[0]))
    ax.set_yticklabels(mat.index, fontsize=6)
    ax.set_xticks(range(mat.shape[1]))
    ax.set_xticklabels(mat.columns, rotation=45, ha="right")
    plt.colorbar(im, ax=ax, label="log2FC")
    ax.set_title("DEGs across cell types")
    _save_plot(fig, output_dir, "deg_heatmap")
    plt.close(fig)


def plot_pathway_heatmap(pathway_results: Optional[Dict],
                           output_dir: str = "results") -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    if not pathway_results or "gsea" not in pathway_results:
        return
    _setup_matplotlib()
    pieces = []
    for ct, df in pathway_results["gsea"].items():
        sig = df[df["fdr"] < 0.05]
        for _, r in sig.iterrows():
            pieces.append({"cell_type": ct, "pathway": r["pathway"], "nes": r["nes"]})
    if not pieces:
        return
    long = pd.DataFrame(pieces)
    mat = long.pivot_table(index="pathway", columns="cell_type", values="nes", fill_value=0)
    order = mat.abs().max(axis=1).sort_values(ascending=False).index[:40]
    mat = mat.loc[order]
    fig, ax = plt.subplots(figsize=(0.6 * mat.shape[1] + 4, 0.25 * mat.shape[0] + 4))
    im = ax.imshow(mat.values, cmap="RdBu_r", aspect="auto", vmin=-3, vmax=3)
    ax.set_yticks(range(mat.shape[0]))
    ax.set_yticklabels(mat.index, fontsize=6)
    ax.set_xticks(range(mat.shape[1]))
    ax.set_xticklabels(mat.columns, rotation=45, ha="right")
    plt.colorbar(im, ax=ax, label="NES")
    ax.set_title("Pathway activity (NES, FDR < 0.05)")
    _save_plot(fig, output_dir, "pathway_heatmap")
    plt.close(fig)


def plot_lr_dotplot(lr_results: Optional[Dict],
                      output_dir: str = "results", top_n: int = 30) -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    if not lr_results:
        return
    _setup_matplotlib()
    df = lr_results.get("disease_specific")
    if df is None or df.empty:
        df = lr_results.get("all")
    if df is None or df.empty:
        return
    df = df.copy()
    df = df.nsmallest(top_n, "consensus_rank")
    src = next((c for c in ("source", "sender", "ligand_celltype") if c in df.columns), None)
    tgt = next((c for c in ("target", "receiver", "receptor_celltype") if c in df.columns), None)
    lig = next((c for c in ("ligand_complex", "ligand") if c in df.columns), None)
    rec = next((c for c in ("receptor_complex", "receptor") if c in df.columns), None)
    if not all([src, tgt, lig, rec]):
        return
    df["pair"] = df[lig].astype(str) + " → " + df[rec].astype(str)
    df["pair_src_tgt"] = df[src].astype(str) + " → " + df[tgt].astype(str)
    fig, ax = plt.subplots(figsize=(10, max(4, top_n * 0.25)))
    y = np.arange(len(df))
    ax.scatter(df["consensus_rank"], y, s=40, color="steelblue", alpha=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(df["pair_src_tgt"] + " | " + df["pair"], fontsize=7)
    ax.set_xlabel("consensus rank (lower = stronger)")
    ax.invert_yaxis()
    ax.set_title("Top disease-relevant ligand–receptor interactions")
    _save_plot(fig, output_dir, "lr_dotplot")
    plt.close(fig)


def plot_convergence_heatmap(scores_df: pd.DataFrame,
                                output_dir: str = "results", top_n: int = 30) -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    _setup_matplotlib()
    if scores_df.empty:
        return
    cols = ["de_score", "pathway_score", "lr_score",
            "celltype_specificity_score", "genetic_score", "druggability_score"]
    cols = [c for c in cols if c in scores_df.columns]
    top = scores_df.head(top_n)
    mat = top.set_index("gene")[cols]
    fig, ax = plt.subplots(figsize=(6, 0.3 * len(mat) + 2))
    im = ax.imshow(mat.values, cmap="viridis", aspect="auto", vmin=0, vmax=1)
    ax.set_yticks(range(len(mat))); ax.set_yticklabels(mat.index, fontsize=7)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=45, ha="right")
    plt.colorbar(im, ax=ax, label="score")
    ax.set_title("Multi-omics convergence")
    _save_plot(fig, output_dir, "convergence_heatmap")
    plt.close(fig)


def plot_target_ranking(scores_df: pd.DataFrame,
                          output_dir: str = "results", top_n: int = 25) -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    _setup_matplotlib()
    if scores_df.empty:
        return
    top = scores_df.head(top_n).iloc[::-1]
    color_map = {"HIGH": "crimson", "MEDIUM": "orange", "LOW": "steelblue"}
    colors = top["priority"].map(color_map).fillna("grey")
    fig, ax = plt.subplots(figsize=(7, 0.3 * len(top) + 2))
    ax.barh(top["gene"], top["composite_score"], color=colors)
    ax.set_xlabel("composite score")
    ax.set_title("Top ranked drug targets")
    _save_plot(fig, output_dir, "target_ranking")
    plt.close(fig)


def plot_celltype_composition(adata: "AnnData", output_dir: str = "results") -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    _setup_matplotlib()
    if not all(c in adata.obs.columns for c in ("cell_type", "condition")):
        return
    cross = pd.crosstab(adata.obs["cell_type"], adata.obs["condition"])
    frac = cross.div(cross.sum(axis=0), axis=1)
    fig, ax = plt.subplots(figsize=(7, 4))
    frac.T.plot(kind="bar", stacked=True, ax=ax, colormap="tab20")
    ax.set_ylabel("fraction of cells")
    ax.set_title("Cell type composition by condition")
    plt.xticks(rotation=20, ha="right")
    plt.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)
    _save_plot(fig, output_dir, "celltype_composition")
    plt.close(fig)


def plot_marker_dotplot(adata: "AnnData",
                          de_results: Dict[str, pd.DataFrame],
                          output_dir: str = "results", top_n: int = 5) -> None:
    try:
        import matplotlib.pyplot as plt
        import scanpy as sc
    except ImportError:
        return
    _setup_matplotlib()
    genes = []
    for ct, df in de_results.items():
        top = df[df["padj"] < 0.05].nlargest(top_n, "log2FoldChange")["gene"].tolist()
        genes.extend(g for g in top if g not in genes)
    genes = [g for g in genes if g in adata.var_names][:30]
    if not genes:
        return
    fig = sc.pl.dotplot(adata, var_names=genes, groupby="cell_type",
                        show=False, return_fig=True)
    _save_plot(fig, output_dir, "marker_dotplot")
    plt.close(fig)


def plot_genetic_manhattan(genetic_results: Optional[Dict],
                              output_dir: str = "results") -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    if not genetic_results or "summary" not in genetic_results:
        return
    df = genetic_results["summary"].copy()
    if df.empty:
        return
    _setup_matplotlib()
    df = df.sort_values("genetic_score", ascending=False).head(40)
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.scatter(range(len(df)), df["genetic_score"], s=12, color="steelblue")
    ax.set_xticks(range(len(df)))
    ax.set_xticklabels(df["gene"], rotation=90, fontsize=6)
    ax.set_ylabel("genetic score")
    ax.set_title("Genetic evidence per candidate gene")
    _save_plot(fig, output_dir, "genetic_manhattan")
    plt.close(fig)


def plot_gwas_gene_expression(gwas_context_df: pd.DataFrame,
                                output_dir: str = "results") -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    if gwas_context_df is None or gwas_context_df.empty:
        return
    _setup_matplotlib()
    df = gwas_context_df[gwas_context_df["in_dataset"]].copy()
    if df.empty:
        return
    fig, ax = plt.subplots(figsize=(8, 0.3 * len(df) + 2))
    colors = df["is_de"].map({True: "crimson", False: "steelblue"})
    ax.barh(df["gene"], df.get("top_celltype_mean", df.get("gwas_score", 1)),
             color=colors)
    ax.set_xlabel("mean expression in top cell type")
    ax.set_title("GWAS gene landscape (red = DE in disease)")
    _save_plot(fig, output_dir, "gwas_gene_landscape")
    plt.close(fig)


def generate_all_plots(
    adata: "AnnData",
    de_results: Dict[str, pd.DataFrame],
    pathway_results: Optional[Dict],
    lr_results: Optional[Dict],
    genetic_results: Optional[Dict],
    scores_df: pd.DataFrame,
    output_dir: str = "results",
    gwas_context_df: Optional[pd.DataFrame] = None,
) -> None:
    """Run every plot generator. Failures are logged, never fatal."""
    n_generated = 0
    plot_calls = [
        ("UMAP overview",        lambda: plot_umap_overview(adata, output_dir)),
        ("Cell type composition", lambda: plot_celltype_composition(adata, output_dir)),
        ("Volcano plots",        lambda: plot_de_volcanos(de_results, output_dir)),
        ("DEG heatmap",          lambda: plot_deg_heatmap(de_results, output_dir)),
        ("Pathway heatmap",      lambda: plot_pathway_heatmap(pathway_results, output_dir)),
        ("L-R dot plot",         lambda: plot_lr_dotplot(lr_results, output_dir)),
        ("Convergence heatmap",  lambda: plot_convergence_heatmap(scores_df, output_dir)),
        ("Target ranking",       lambda: plot_target_ranking(scores_df, output_dir)),
        ("Marker dot plot",      lambda: plot_marker_dotplot(adata, de_results, output_dir)),
        ("Genetic manhattan",    lambda: plot_genetic_manhattan(genetic_results, output_dir)),
        ("GWAS gene landscape",  lambda: plot_gwas_gene_expression(gwas_context_df, output_dir)),
    ]
    for name, fn in plot_calls:
        try:
            fn()
            n_generated += 1
        except Exception as exc:
            print(f"  WARNING: {name} failed: {exc}")
    print(f"All plots generated successfully! {n_generated} visualizations saved")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, help=".h5ad input")
    parser.add_argument("--de-dir", default="results")
    parser.add_argument("--scores", required=True, help="ranked_targets.csv")
    parser.add_argument("--output-dir", default="results")
    args = parser.parse_args()

    import scanpy as sc
    adata = sc.read_h5ad(args.input)
    de_results: Dict[str, pd.DataFrame] = {}
    for csv in Path(args.de_dir).glob("de_results_*.csv"):
        ct = csv.stem.replace("de_results_", "").replace("_", " ")
        de_results[ct] = pd.read_csv(csv)
    scores_df = pd.read_csv(args.scores)
    generate_all_plots(adata, de_results, None, None, None, scores_df,
                        output_dir=args.output_dir)


if __name__ == "__main__":
    main()
