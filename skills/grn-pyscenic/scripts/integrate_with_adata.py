"""Attach AUCell regulon activities to an AnnData and persist to h5ad.

After running the SCENIC pipeline, drop the cells × regulons matrix into
``adata.obsm["X_aucell"]`` and put each top regulon's activity into
``adata.obs[regulon_name]`` so downstream Scanpy plots can colour by regulon.

Example:
    python integrate_with_adata.py --adata pbmc.h5ad \\
        --aucell aucell_matrix.csv --regulons regulons.pkl \\
        --out adata_with_scenic.h5ad
"""

from __future__ import annotations

import argparse
import pickle
import sys
from typing import List, Optional

try:
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import anndata as ad
except ImportError:
    sys.exit("Install with: pip install scanpy anndata pandas numpy")


def integrate_with_adata(
    adata: "ad.AnnData",
    auc_matrix: "pd.DataFrame",
    regulons: Optional[List] = None,
    top_n_regulons_to_obs: int = 20,
    output_file: Optional[str] = None,
) -> "ad.AnnData":
    """Embed AUCell scores into ``adata.obsm`` and write to disk if requested.

    Parameters
    ----------
    adata : AnnData
    auc_matrix : DataFrame (cells × regulons)
    regulons : list of pyscenic Regulon (optional, used to record TF names in uns)
    top_n_regulons_to_obs : int
        Most-variable regulons that also get a column in ``adata.obs`` for
        UMAP-style colouring.
    output_file : str or None
        If set, write the resulting AnnData here.
    """
    common = adata.obs_names.intersection(auc_matrix.index)
    if len(common) < adata.n_obs:
        print(f"  joining: {len(common)} of {adata.n_obs} cells appear in AUCell matrix")
    auc_aligned = auc_matrix.reindex(adata.obs_names).fillna(0.0)
    adata.obsm["X_aucell"] = auc_aligned.values.astype(np.float32)
    adata.uns["aucell_regulons"] = list(auc_aligned.columns)

    # Pick top-N most variable regulons → adata.obs
    var_per_reg = auc_aligned.var().sort_values(ascending=False)
    top_regs = var_per_reg.head(top_n_regulons_to_obs).index
    for reg in top_regs:
        adata.obs[reg] = auc_aligned[reg].values

    if regulons is not None:
        adata.uns["aucell_regulon_tf"] = {
            r.name: r.transcription_factor for r in regulons
        }
        adata.uns["aucell_regulon_size"] = {
            r.name: int(len(r.gene2weight)) for r in regulons
        }

    if output_file:
        adata.write(output_file)
        print(f"  → {output_file}")
    print(f"✓ Integration completed: regulon activities added to adata.obsm['X_aucell']")
    return adata


def _load_auc(path: str) -> "pd.DataFrame":
    return pd.read_parquet(path) if path.endswith(".parquet") else pd.read_csv(path, index_col=0)


def _load_regulons(path: str):
    with open(path, "rb") as f:
        return pickle.load(f)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--adata", required=True)
    parser.add_argument("--aucell", required=True, help="aucell_matrix.csv or .parquet")
    parser.add_argument("--regulons", default=None, help="optional regulons.pkl")
    parser.add_argument("--top-n", type=int, default=20)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    adata = sc.read_h5ad(args.adata)
    auc = _load_auc(args.aucell)
    regulons = _load_regulons(args.regulons) if args.regulons else None
    integrate_with_adata(adata, auc, regulons=regulons,
                         top_n_regulons_to_obs=args.top_n,
                         output_file=args.out)


if __name__ == "__main__":
    main()
