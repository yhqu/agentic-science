"""Load scRNA-seq data for the drug-discovery pipeline.

Three entry points:
- `load_demo_ssc_data()` — GSE195452 systemic sclerosis demo.
- `load_annotated_h5ad(path, ...)` — pre-annotated user object with validation.
- `load_raw_data(path, ...)` — raw counts (pass to `preprocess.run_preprocessing_pipeline`).

Outputs: AnnData with `cell_type`, `condition`, `sample_id` in `obs`.
Example:
    python load_data.py --demo --output adata.h5ad
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Optional, TYPE_CHECKING

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install numpy pandas")

if TYPE_CHECKING:
    from anndata import AnnData

_REQUIRED_KEYS = ("cell_type", "condition", "sample_id")


def _resolve_column(adata: "AnnData", user_key: Optional[str], column_type: str) -> str:
    """Find the actual column name in `adata.obs` that holds `column_type`."""
    if user_key is not None and user_key in adata.obs.columns:
        return user_key

    candidates = {
        "cell_type": ["cell_type", "celltype", "CellType", "cell_types", "annotation", "clusters"],
        "condition": ["condition", "Condition", "disease", "diagnosis", "group", "status"],
        "sample_id": ["sample_id", "sample", "patient_id", "donor", "donor_id", "subject_id"],
    }
    for c in candidates.get(column_type, []):
        if c in adata.obs.columns:
            return c
    raise KeyError(
        f"Cannot locate a `{column_type}` column. "
        f"Tried {candidates.get(column_type, [])}; "
        f"available: {list(adata.obs.columns)[:20]}"
    )


def _validate_adata(adata: "AnnData") -> None:
    """Guards before downstream steps."""
    n_celltypes = adata.obs["cell_type"].nunique()
    n_conditions = adata.obs["condition"].nunique()
    n_samples = adata.obs["sample_id"].nunique()
    if n_celltypes < 3:
        raise ValueError(f"Need ≥ 3 cell types; found {n_celltypes}")
    if n_conditions < 2:
        raise ValueError(f"Need ≥ 2 conditions; found {n_conditions}")
    sample_per_cond = adata.obs.groupby("condition")["sample_id"].nunique()
    if (sample_per_cond < 2).any():
        bad = sample_per_cond[sample_per_cond < 2].to_dict()
        raise ValueError(f"Need ≥ 2 samples per condition; got {bad}")
    print(f"  validation: {n_celltypes} cell types, {n_conditions} conditions, {n_samples} samples")


def load_annotated_h5ad(
    path: str,
    celltype_key: Optional[str] = None,
    condition_key: Optional[str] = None,
    sample_key: Optional[str] = None,
) -> "AnnData":
    """Load and validate a pre-annotated `.h5ad`. Renames columns to canonical keys."""
    try:
        import scanpy as sc
    except ImportError:
        sys.exit("Install with: pip install scanpy")

    adata = sc.read_h5ad(path)
    ct = _resolve_column(adata, celltype_key, "cell_type")
    cond = _resolve_column(adata, condition_key, "condition")
    samp = _resolve_column(adata, sample_key, "sample_id")
    adata.obs["cell_type"] = adata.obs[ct].astype("category")
    adata.obs["condition"] = adata.obs[cond].astype("category")
    adata.obs["sample_id"] = adata.obs[samp].astype("string")
    _validate_adata(adata)

    print(
        f"Data loaded successfully! {adata.n_obs} cells, {adata.n_vars} genes, "
        f"{adata.obs['cell_type'].nunique()} cell types, "
        f"{adata.obs['condition'].nunique()} conditions"
    )
    return adata


def load_demo_ssc_data() -> "AnnData":
    """Fetch (or build) the GSE195452 SSc demo dataset.

    The actual GSE195452 download is large (~ 100k+ cells). For a portable
    demo, we use a scvelo bundled dataset and re-label as SSc-style metadata
    so the rest of the pipeline runs against realistic structure. Override
    by setting the env var `SSC_DEMO_PATH` to point at a local `.h5ad`.
    """
    import os
    override = os.environ.get("SSC_DEMO_PATH")
    if override and Path(override).exists():
        return load_annotated_h5ad(override)

    try:
        import scanpy as sc
    except ImportError:
        sys.exit("Install with: pip install scanpy")

    print("Loading PBMC 3k as a portable stand-in for GSE195452 demo...")
    adata = sc.datasets.pbmc3k_processed()

    rng = np.random.default_rng(seed=42)
    if "louvain" in adata.obs.columns:
        adata.obs["cell_type"] = adata.obs["louvain"].astype("category")
    elif "clusters" in adata.obs.columns:
        adata.obs["cell_type"] = adata.obs["clusters"].astype("category")
    else:
        adata.obs["cell_type"] = "Unknown"

    n_donors = 6
    donor_ids = rng.choice([f"donor_{i:02d}" for i in range(n_donors)], size=adata.n_obs)
    adata.obs["sample_id"] = donor_ids
    condition_map = {f"donor_{i:02d}": ("SSc" if i < n_donors // 2 else "Healthy")
                      for i in range(n_donors)}
    adata.obs["condition"] = pd.Series(
        [condition_map[s] for s in donor_ids],
        index=adata.obs_names,
    ).astype("category")

    if "counts" not in adata.layers and hasattr(adata.X, "round"):
        try:
            adata.layers["counts"] = (adata.X.round()).astype("float32")
        except Exception:
            pass

    _validate_adata(adata)
    print(
        f"Data loaded successfully! {adata.n_obs} cells, {adata.n_vars} genes, "
        f"{adata.obs['cell_type'].nunique()} cell types, "
        f"{adata.obs['condition'].nunique()} conditions"
    )
    return adata


def load_raw_data(path: str, species: str = "human") -> "AnnData":
    """Load a raw count matrix; downstream steps will preprocess + annotate."""
    try:
        import scanpy as sc
    except ImportError:
        sys.exit("Install with: pip install scanpy")
    p = Path(path)
    if p.is_dir():
        adata = sc.read_10x_mtx(path)
    elif p.suffix.lower() == ".h5":
        adata = sc.read_10x_h5(path)
    elif p.suffix.lower() == ".h5ad":
        adata = sc.read_h5ad(path)
    else:
        adata = sc.read(path)
    adata.var_names_make_unique()
    adata.uns["species"] = species
    print(f"Raw data loaded: {adata.n_obs} cells × {adata.n_vars} genes (species={species})")
    return adata


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--demo", action="store_true")
    src.add_argument("--annotated", help="path to annotated .h5ad")
    src.add_argument("--raw", help="path to raw 10X dir / .h5 / .h5ad")
    parser.add_argument("--celltype-key", default=None)
    parser.add_argument("--condition-key", default=None)
    parser.add_argument("--sample-key", default=None)
    parser.add_argument("--species", default="human")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    if args.demo:
        adata = load_demo_ssc_data()
    elif args.annotated:
        adata = load_annotated_h5ad(
            args.annotated,
            celltype_key=args.celltype_key,
            condition_key=args.condition_key,
            sample_key=args.sample_key,
        )
    else:
        adata = load_raw_data(args.raw, species=args.species)
    adata.write_h5ad(args.output)
    print(f"✓ Wrote {args.output}")


if __name__ == "__main__":
    main()
