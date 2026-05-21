#!/usr/bin/env python3
"""PCA and UMAP for dimensionality reduction before clustering or visualization.

Use PCA before clustering when n_features > 1000. Keep components
covering 80-95% of variance (typically 20-50 PCs for bulk omics).
Use UMAP for visualization only — do NOT cluster on UMAP output.

Inputs (Python API):
    apply_pca(X, n_components)   ->  (X_pca, pca_model, explained_variance)
    apply_umap(X, n_components)  ->  (X_umap, umap_model)

Inputs (CLI):
    --input PATH         Data CSV.
    --method {pca,umap}  Reduction method.
    --n-components N     Number of output dimensions (default 50 for PCA, 2 for UMAP).
    --output PATH        Output CSV for the reduced matrix.

Outputs:
    Reduced (n × k) matrix; prints variance explained for PCA.

Example:
    python3 dimensionality_reduction.py --input X.csv --method pca --n-components 30 --output X_pca.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
    from sklearn.decomposition import PCA
except ImportError:
    sys.exit("Install with: pip install numpy pandas scikit-learn")


def apply_pca(X: np.ndarray,
              n_components: int = 50,
              random_state: int = 42) -> tuple[np.ndarray, PCA, np.ndarray]:
    """Standard PCA. Returns (X_pca, fitted PCA, per-component variance fraction)."""
    n_components = min(n_components, *X.shape)
    model = PCA(n_components=n_components, random_state=random_state)
    X_pca = model.fit_transform(X)
    print(f"PCA: {X.shape[1]} -> {n_components} components, "
          f"cumulative variance = {model.explained_variance_ratio_.sum():.1%}")
    return X_pca, model, model.explained_variance_ratio_


def apply_umap(X: np.ndarray,
               n_components: int = 2,
               n_neighbors:  int = 15,
               min_dist:     float = 0.1,
               random_state: int = 42):
    """UMAP for visualization. Returns (X_umap, fitted reducer)."""
    try:
        import umap
    except ImportError:
        sys.exit("Install with: pip install umap-learn")
    reducer = umap.UMAP(
        n_components=n_components,
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        random_state=random_state,
    )
    X_umap = reducer.fit_transform(X)
    print(f"UMAP: {X.shape[1]} -> {n_components} components "
          f"(n_neighbors={n_neighbors}, min_dist={min_dist})")
    return X_umap, reducer


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input",  required=True, type=Path)
    parser.add_argument("--method", choices=["pca", "umap"], default="pca")
    parser.add_argument("--n-components", type=int, default=None)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--random-state", type=int, default=42)
    args = parser.parse_args()

    sep = "\t" if args.input.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    df  = pd.read_csv(args.input, sep=sep, index_col=0)
    X   = df.to_numpy(dtype=float)

    n_comp = args.n_components if args.n_components is not None else \
             (50 if args.method == "pca" else 2)

    if args.method == "pca":
        Xr, _, var = apply_pca(X, n_components=n_comp,
                               random_state=args.random_state)
        col_names = [f"PC{i+1}" for i in range(Xr.shape[1])]
    else:
        Xr, _ = apply_umap(X, n_components=n_comp,
                           random_state=args.random_state)
        col_names = [f"UMAP{i+1}" for i in range(Xr.shape[1])]

    out_df = pd.DataFrame(Xr, index=df.index, columns=col_names)
    if args.output is None:
        out_df.to_csv(sys.stdout)
    else:
        out_df.to_csv(args.output)
        print(f"✓ wrote {args.method.upper()} embedding: {args.output} "
              f"({Xr.shape[0]} samples × {Xr.shape[1]} components)")


if __name__ == "__main__":
    main()
