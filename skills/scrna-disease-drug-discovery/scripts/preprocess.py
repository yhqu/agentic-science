"""Minimal preprocessing for raw counts: QC + normalization + clustering + annotation.

Used only when `load_raw_data` was called. Pre-annotated input skips this entirely.

Inputs:  AnnData with raw counts (`adata.X` integers, no metadata).
Output:  AnnData with cluster labels + (optional CellTypist) cell type annotations.
Example:
    python preprocess.py --input raw.h5ad --output processed.h5ad --species human
"""

from __future__ import annotations

import argparse
import sys
from typing import Optional, TYPE_CHECKING

try:
    import numpy as np
except ImportError:
    sys.exit("Install with: pip install numpy")

if TYPE_CHECKING:
    from anndata import AnnData


def check_annotation_status(adata: "AnnData") -> bool:
    """Return True if the object already has cell type / condition / sample columns."""
    return all(k in adata.obs.columns for k in ("cell_type", "condition", "sample_id"))


def _is_outlier(series, n_mads: float = 5) -> "np.ndarray":
    s = series.to_numpy()
    med = np.median(s)
    mad = np.median(np.abs(s - med))
    return (s < med - n_mads * mad) | (s > med + n_mads * mad)


def _filter_by_mad(adata: "AnnData", n_mads: float = 5, min_genes: int = 200) -> "AnnData":
    """Adaptive QC: filter on log1p(total_counts), log1p(n_genes), pct_counts_mt."""
    try:
        import scanpy as sc
    except ImportError:
        sys.exit("Install with: pip install scanpy")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None,
                                log1p=True, inplace=True)
    mask = (
        _is_outlier(adata.obs["log1p_total_counts"], n_mads=n_mads)
        | _is_outlier(adata.obs["log1p_n_genes_by_counts"], n_mads=n_mads)
        | _is_outlier(adata.obs["pct_counts_mt"], n_mads=n_mads)
    )
    keep = ~mask
    if min_genes > 0:
        keep &= adata.obs["n_genes_by_counts"].to_numpy() >= min_genes
    print(f"  MAD filter (nmads={n_mads}): kept {int(keep.sum())} / {adata.n_obs}")
    return adata[keep, :].copy()


def _run_scrublet(adata: "AnnData", random_state: int = 0) -> "AnnData":
    try:
        import scrublet as scr
    except ImportError:
        print("  scrublet not installed; skipping doublet detection")
        adata.obs["predicted_doublet"] = False
        return adata
    s = scr.Scrublet(adata.X, random_state=random_state)
    scores, predicted = s.scrub_doublets(min_counts=2, min_cells=3, n_prin_comps=30)
    adata.obs["doublet_score"] = scores
    adata.obs["predicted_doublet"] = predicted
    keep = ~predicted
    print(f"  scrublet: kept {int(keep.sum())} / {adata.n_obs} cells")
    return adata[keep, :].copy()


def _annotate_celltypist(adata: "AnnData", model_name: Optional[str] = None) -> "AnnData":
    """Best-effort automated annotation. Falls back to leiden cluster IDs."""
    try:
        import celltypist
    except ImportError:
        print("  celltypist not installed; using leiden cluster IDs as cell_type")
        adata.obs["cell_type"] = adata.obs.get("leiden", "0").astype("string")
        return adata
    model = model_name or "Immune_All_Low.pkl"
    try:
        preds = celltypist.annotate(adata, model=model, majority_voting=True)
        adata = preds.to_adata()
        adata.obs["cell_type"] = adata.obs["majority_voting"].astype("category")
    except Exception as exc:
        print(f"  celltypist failed ({exc}); falling back to leiden IDs")
        adata.obs["cell_type"] = adata.obs.get("leiden", "0").astype("string")
    return adata


def run_preprocessing_pipeline(
    adata: "AnnData",
    species: str = "human",
    n_top_genes: int = 2000,
    n_pcs: int = 30,
    resolution: float = 0.6,
) -> "AnnData":
    """End-to-end preprocessing: QC, normalization, clustering, annotation."""
    try:
        import scanpy as sc
    except ImportError:
        sys.exit("Install with: pip install scanpy")

    print("Preprocessing raw data...")
    mito = "MT-" if species.lower() == "human" else "mt-"
    adata.var["mt"] = adata.var_names.str.startswith(mito)

    adata = _filter_by_mad(adata, n_mads=5, min_genes=200)
    adata = _run_scrublet(adata)

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, flavor="seurat_v3",
                                 layer="counts")
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=50)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs)
    sc.tl.umap(adata, random_state=42)
    sc.tl.leiden(adata, resolution=resolution, random_state=42)

    if "condition" not in adata.obs.columns:
        adata.obs["condition"] = "Unknown"
    if "sample_id" not in adata.obs.columns:
        adata.obs["sample_id"] = "sample_1"

    adata = _annotate_celltypist(adata)
    print(f"✓ Preprocessing complete: {adata.n_obs} cells × {adata.n_vars} genes")
    return adata


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, help=".h5ad input")
    parser.add_argument("--output", required=True, help=".h5ad output")
    parser.add_argument("--species", default="human")
    parser.add_argument("--n-top-genes", type=int, default=2000)
    parser.add_argument("--n-pcs", type=int, default=30)
    parser.add_argument("--resolution", type=float, default=0.6)
    args = parser.parse_args()

    import scanpy as sc
    adata = sc.read_h5ad(args.input)
    adata = run_preprocessing_pipeline(
        adata,
        species=args.species,
        n_top_genes=args.n_top_genes,
        n_pcs=args.n_pcs,
        resolution=args.resolution,
    )
    adata.write_h5ad(args.output)
    print(f"✓ Wrote {args.output}")


if __name__ == "__main__":
    main()
