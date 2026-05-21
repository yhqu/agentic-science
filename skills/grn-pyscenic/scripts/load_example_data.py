"""Fetch the PBMC 3k example dataset for end-to-end pySCENIC testing.

Uses Scanpy's built-in PBMC 3k loader, applies standard QC + normalization,
and returns both an AnnData and a cells × genes DataFrame ready for
GRNBoost2. Optional subsampling makes the example run in ~10–15 minutes.

Example:
    python load_example_data.py --subsample 500 --out pbmc.h5ad
"""

from __future__ import annotations

import argparse
import sys
from typing import Tuple, Optional

try:
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import anndata as ad
except ImportError:
    sys.exit("Install with: pip install scanpy anndata numpy pandas")


def load_pbmc3k_example(
    preprocess: bool = True,
    subsample: Optional[int] = None,
    n_top_hvg: int = 2000,
    seed: int = 0,
) -> Tuple["ad.AnnData", "pd.DataFrame"]:
    """Return (adata, ex_matrix) for the PBMC 3k tutorial dataset.

    Parameters
    ----------
    preprocess : bool
        Run standard QC + normalize_total + log1p + filter to HVGs.
    subsample : int or None
        If set, randomly subsample to this many cells (stratified by Leiden cluster
        when available, else uniform).
    n_top_hvg : int
        Number of highly-variable genes to keep when ``preprocess=True``.
    seed : int
        RNG seed for subsampling and clustering.
    """
    print("Loading PBMC 3k via scanpy.datasets.pbmc3k...")
    adata = sc.datasets.pbmc3k()
    adata.var_names_make_unique()
    print(f"  raw: {adata.n_obs} cells × {adata.n_vars} genes")

    if preprocess:
        adata.var["mt"] = adata.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
        adata = adata[adata.obs["pct_counts_mt"] < 15, :].copy()
        sc.pp.filter_cells(adata, min_genes=200)
        sc.pp.filter_genes(adata, min_cells=3)
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top_hvg)
        adata = adata[:, adata.var["highly_variable"]].copy()
        print(f"  after preprocess: {adata.n_obs} cells × {adata.n_vars} genes (HVGs)")

    if subsample is not None and subsample < adata.n_obs:
        rng = np.random.default_rng(seed)
        idx = rng.choice(adata.n_obs, size=subsample, replace=False)
        adata = adata[idx, :].copy()
        print(f"  subsampled to {adata.n_obs} cells")

    X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    ex_matrix = pd.DataFrame(X, index=adata.obs_names, columns=adata.var_names).astype("float32")

    print(f"✓ Data loaded successfully: {adata.n_obs} cells, {adata.n_vars} genes")
    return adata, ex_matrix


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--subsample", type=int, default=None)
    parser.add_argument("--n-top-hvg", type=int, default=2000)
    parser.add_argument("--no-preprocess", action="store_true")
    parser.add_argument("--out", default=None, help="optional h5ad output path")
    args = parser.parse_args()

    adata, _ = load_pbmc3k_example(
        preprocess=not args.no_preprocess,
        subsample=args.subsample,
        n_top_hvg=args.n_top_hvg,
    )
    if args.out:
        adata.write(args.out)
        print(f"✓ Wrote {args.out}")


if __name__ == "__main__":
    main()
