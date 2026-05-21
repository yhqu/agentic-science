"""Load scRNA-seq expression for pySCENIC and return both AnnData and a cells × genes DataFrame.

Accepts h5ad, loom, and CSV/TSV (genes × cells or cells × genes — both
orientations are auto-detected). The DataFrame returned is cells × genes
with float values, which is what `arboreto.grnboost2` expects.

Example:
    python load_expression_data.py --in scrnaseq.h5ad --out-ex ex_matrix.parquet
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Tuple

try:
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import anndata as ad
except ImportError:
    sys.exit("Install with: pip install scanpy anndata numpy pandas")


def load_expression_data(path: str) -> Tuple["ad.AnnData", "pd.DataFrame"]:
    """Return (adata, ex_matrix) where ex_matrix is cells × genes."""
    suffix = Path(path).suffix.lower()
    if suffix == ".h5ad":
        adata = sc.read_h5ad(path)
    elif suffix == ".loom":
        adata = sc.read_loom(path)
    elif suffix in {".csv", ".tsv", ".txt"}:
        sep = "\t" if suffix in {".tsv", ".txt"} else ","
        df = pd.read_csv(path, sep=sep, index_col=0)
        # Detect orientation — genes are usually rows in CSVs
        if df.shape[0] > df.shape[1]:
            df = df.T
        adata = ad.AnnData(X=df.values, obs=pd.DataFrame(index=df.index),
                           var=pd.DataFrame(index=df.columns))
    else:
        raise ValueError(f"Unsupported extension: {suffix!r}")

    adata.var_names_make_unique()
    X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    ex_matrix = pd.DataFrame(X, index=adata.obs_names, columns=adata.var_names).astype("float32")

    print(f"✓ Data loaded successfully: {adata.n_obs} cells, {adata.n_vars} genes")
    return adata, ex_matrix


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--in", dest="in_path", required=True)
    parser.add_argument("--out-h5ad", default=None)
    parser.add_argument("--out-ex", default=None,
                        help="Optional parquet path for the cells × genes matrix")
    args = parser.parse_args()
    adata, ex = load_expression_data(args.in_path)
    if args.out_h5ad:
        adata.write(args.out_h5ad)
        print(f"✓ Wrote {args.out_h5ad}")
    if args.out_ex:
        ex.to_parquet(args.out_ex)
        print(f"✓ Wrote {args.out_ex}")


if __name__ == "__main__":
    main()
