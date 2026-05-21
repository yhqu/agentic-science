"""Pathway enrichment per cell type: GSEA (gseapy) + activity scores (decoupler).

Inputs:  DE results dict from `pseudobulk_de.run_pseudobulk_de`.
Outputs: dict of `{cell_type: GSEA DataFrame}` + a pathway activity matrix.
Example:
    python pathway_enrichment.py --input adata.h5ad --de-dir results \\
        --output-dir results --species human
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple, TYPE_CHECKING

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install numpy pandas")

if TYPE_CHECKING:
    from anndata import AnnData


_DEFAULT_GSEA_LIBS = (
    "KEGG_2021_Human",
    "Reactome_2022",
    "GO_Biological_Process_2023",
    "MSigDB_Hallmark_2020",
)


def _prepare_ranked_genes(de_df: pd.DataFrame) -> pd.Series:
    """Build the signed −log10(padj) ranking for GSEA prerank."""
    df = de_df.dropna(subset=["padj", "log2FoldChange"]).copy()
    df["score"] = np.sign(df["log2FoldChange"]) * -np.log10(np.maximum(df["padj"], 1e-300))
    df = df.sort_values("score", ascending=False)
    return df.set_index("gene")["score"]


def _standardize_gsea_columns(res_df: pd.DataFrame) -> pd.DataFrame:
    """gseapy column names changed between versions; normalize to a stable set."""
    rename_map = {
        "Term": "pathway", "Name": "pathway", "Pathway": "pathway",
        "ES": "es", "NES": "nes",
        "FDR q-val": "fdr", "FDR": "fdr", "fdr_qval": "fdr",
        "NOM p-val": "pvalue", "nom_pval": "pvalue", "P-value": "pvalue",
        "Lead_genes": "leading_edge", "Leading_edge": "leading_edge",
    }
    res = res_df.rename(columns=rename_map)
    needed = {"pathway": "", "es": np.nan, "nes": np.nan, "pvalue": np.nan,
              "fdr": np.nan, "leading_edge": ""}
    for col, default in needed.items():
        if col not in res.columns:
            res[col] = default
    return res[["pathway", "es", "nes", "pvalue", "fdr", "leading_edge"]]


def run_gsea_per_celltype(
    de_results: Dict[str, pd.DataFrame],
    gsea_libs: Tuple[str, ...] = _DEFAULT_GSEA_LIBS,
    organism: str = "Human",
    output_dir: Optional[str] = None,
    fdr_threshold_report: float = 0.25,
    min_de_genes: int = 10,
) -> Dict[str, pd.DataFrame]:
    """Run GSEA prerank per cell type. Skips cell types with too-few DEGs."""
    try:
        import gseapy as gp
    except ImportError:
        sys.exit("Install with: pip install gseapy")

    out: Dict[str, pd.DataFrame] = {}
    if output_dir:
        Path(output_dir).mkdir(parents=True, exist_ok=True)

    for ct, df in de_results.items():
        ranked = _prepare_ranked_genes(df)
        n_sig = int((df["padj"] < 0.05).sum())
        if n_sig < min_de_genes:
            print(f"  skipping GSEA for {ct} (only {n_sig} DE genes)")
            continue
        rows = []
        for lib in gsea_libs:
            try:
                res = gp.prerank(
                    rnk=ranked,
                    gene_sets=lib,
                    organism=organism,
                    min_size=10, max_size=500,
                    permutation_num=200,
                    no_plot=True,
                    seed=42,
                    verbose=False,
                ).res2d
                res["library"] = lib
                rows.append(res)
            except Exception as exc:
                print(f"  {ct} × {lib}: GSEA failed ({exc})")
        if not rows:
            continue
        combined = _standardize_gsea_columns(pd.concat(rows, ignore_index=True))
        combined["cell_type"] = ct
        combined = combined.sort_values("nes", ascending=False)
        sig = combined[combined["fdr"] < fdr_threshold_report]
        if output_dir:
            safe = ct.replace("/", "_").replace(" ", "_")
            combined.to_csv(Path(output_dir) / f"pathway_enrichment_{safe}.csv", index=False)
        out[ct] = combined
        print(f"  ✓ {ct}: {sig.shape[0]} pathways at FDR<{fdr_threshold_report}")

    return out


def run_decoupler_pathway_activity(
    adata: "AnnData",
    network: str = "progeny",
    organism: str = "human",
    output_dir: Optional[str] = None,
) -> Optional[pd.DataFrame]:
    """Cell-level pathway activity via decoupler (PROGENy / DoRothEA / etc.)."""
    try:
        import decoupler as dc
    except ImportError:
        print("  decoupler not installed; skipping activity scoring")
        return None
    if network.lower() == "progeny":
        net = dc.get_progeny(organism=organism, top=500)
        method = "mlm"
    elif network.lower() == "dorothea":
        net = dc.get_collectri(organism=organism)
        method = "ulm"
    else:
        raise ValueError(f"Unknown network {network!r}; use 'progeny' or 'dorothea'")

    print(f"decoupler {method} on {network} ({adata.n_obs} cells × {net.shape[0]} interactions)")
    try:
        dc.run_methods(adata, net=net, methods=[method], use_raw=False, verbose=False)
        act_key = f"{method}_estimate"
        if act_key not in adata.obsm:
            return None
        act = adata.obsm[act_key]
        if hasattr(act, "values"):
            df = pd.DataFrame(act.values, index=adata.obs_names, columns=act.columns)
        else:
            df = pd.DataFrame(act, index=adata.obs_names)
        if output_dir:
            Path(output_dir).mkdir(parents=True, exist_ok=True)
            df.groupby(adata.obs["cell_type"].astype(str).values).mean().to_csv(
                Path(output_dir) / "pathway_activity_scores.csv"
            )
        return df
    except Exception as exc:
        print(f"  decoupler failed: {exc}")
        return None


def identify_disease_pathways(
    gsea_results: Dict[str, pd.DataFrame],
    fdr_threshold: float = 0.05,
) -> pd.DataFrame:
    """Cross-cell-type pathway summary at the stricter FDR threshold."""
    rows: List[Dict] = []
    for ct, df in gsea_results.items():
        sig = df[df["fdr"] < fdr_threshold]
        for _, row in sig.iterrows():
            rows.append({
                "cell_type": ct,
                "pathway": row["pathway"],
                "nes": row["nes"],
                "fdr": row["fdr"],
                "library": row.get("library", ""),
            })
    return pd.DataFrame(rows)


def run_pathway_analysis(
    adata: "AnnData",
    de_results: Dict[str, pd.DataFrame],
    species: str = "human",
    gsea_libs: Tuple[str, ...] = _DEFAULT_GSEA_LIBS,
    output_dir: str = "results",
    fdr_threshold_report: float = 0.25,
) -> Dict:
    """Wrap GSEA + decoupler activity into one results dict."""
    organism = "Human" if species.lower() == "human" else "Mouse"
    gsea = run_gsea_per_celltype(
        de_results,
        gsea_libs=gsea_libs,
        organism=organism,
        output_dir=output_dir,
        fdr_threshold_report=fdr_threshold_report,
    )
    activity = run_decoupler_pathway_activity(
        adata, network="progeny", organism=species.lower(),
        output_dir=output_dir,
    )
    disease_pathways = identify_disease_pathways(gsea, fdr_threshold=0.05)
    return {
        "gsea": gsea,
        "activity": activity,
        "disease_pathways": disease_pathways,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, help=".h5ad input")
    parser.add_argument("--de-dir", required=True, help="dir containing de_results_*.csv")
    parser.add_argument("--output-dir", default="results")
    parser.add_argument("--species", default="human")
    args = parser.parse_args()

    import scanpy as sc
    adata = sc.read_h5ad(args.input)
    de_results: Dict[str, pd.DataFrame] = {}
    for csv in Path(args.de_dir).glob("de_results_*.csv"):
        ct = csv.stem.replace("de_results_", "").replace("_", " ")
        de_results[ct] = pd.read_csv(csv)
    print(f"loaded DE results for {len(de_results)} cell types")
    run_pathway_analysis(adata, de_results, species=args.species, output_dir=args.output_dir)


if __name__ == "__main__":
    main()
