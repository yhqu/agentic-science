#!/usr/bin/env python3
"""Load and prepare a data matrix for clustering.

Reads CSV/TSV/Excel/HDF5; validates orientation; handles missing values;
optionally normalizes (z-score, min-max, robust); returns numpy array
plus sample and feature names.

Inputs (CLI):
    --input PATH               Data file.
    --normalize METHOD         One of: none, zscore, minmax, robust (default zscore).
    --impute METHOD            One of: none, median, mean (default median).
    --transpose                If set, transpose so rows become samples after reading.
    --min-variance X           Drop features with variance below X (default 1e-10).
    --output PATH              Optional CSV for the cleaned matrix.

Outputs (Python API):
    (X: ndarray, sample_names: list[str], feature_names: list[str])

Example:
    python3 prepare_data.py --input matrix.csv --normalize zscore --output X_ready.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import numpy  as np
    import pandas as pd
except ImportError:
    sys.exit("Install with: pip install numpy pandas")


def _read_matrix(path: Path) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix in (".csv",):
        return pd.read_csv(path, index_col=0)
    if suffix in (".tsv", ".tab", ".txt"):
        return pd.read_csv(path, sep="\t", index_col=0)
    if suffix in (".xlsx", ".xls"):
        return pd.read_excel(path, index_col=0)
    if suffix in (".h5", ".hdf5"):
        return pd.read_hdf(path)
    raise ValueError(f"Unsupported file extension: {suffix}")


def _impute(df: pd.DataFrame, method: str) -> pd.DataFrame:
    if method == "none":
        if df.isna().any().any():
            raise ValueError("Matrix contains NaN but --impute none was set.")
        return df
    if method == "median":
        return df.fillna(df.median(numeric_only=True))
    if method == "mean":
        return df.fillna(df.mean(numeric_only=True))
    raise ValueError(f"Unknown impute method: {method}")


def _normalize(X: np.ndarray, method: str) -> np.ndarray:
    if method == "none":
        return X
    if method == "zscore":
        mu, sd = X.mean(axis=0), X.std(axis=0) + 1e-12
        return (X - mu) / sd
    if method == "minmax":
        mn, mx = X.min(axis=0), X.max(axis=0)
        return (X - mn) / (mx - mn + 1e-12)
    if method == "robust":
        med = np.median(X, axis=0)
        iqr = np.percentile(X, 75, axis=0) - np.percentile(X, 25, axis=0)
        return (X - med) / (iqr + 1e-12)
    raise ValueError(f"Unknown normalize method: {method}")


def load_and_prepare_data(
    input_path: str | Path,
    normalize_method: str = "zscore",
    impute_method:    str = "median",
    transpose:        bool = False,
    min_variance:     float = 1e-10,
) -> tuple[np.ndarray, list[str], list[str]]:
    """Read, validate, impute, optionally transpose, and normalize a matrix."""
    df = _read_matrix(Path(input_path))
    if transpose:
        df = df.T

    print(f"loaded {input_path}: {df.shape[0]} samples × {df.shape[1]} features")
    n_missing = int(df.isna().sum().sum())
    if n_missing:
        print(f"  imputing {n_missing} missing values via {impute_method}")
    df = _impute(df, impute_method)

    X = df.to_numpy(dtype=float)
    if not np.isfinite(X).all():
        raise ValueError("Non-finite values remain after imputation.")

    # Drop low-variance features (after imputation, before normalization)
    feat_var = X.var(axis=0)
    keep     = feat_var > min_variance
    if not keep.all():
        print(f"  dropping {(~keep).sum()} low-variance features (var < {min_variance})")
        X = X[:, keep]
        feature_names = [n for n, k in zip(df.columns, keep) if k]
    else:
        feature_names = list(df.columns)

    X = _normalize(X, normalize_method)
    sample_names = list(df.index.astype(str))

    print(f"✓ prepared matrix: {X.shape[0]} samples × {X.shape[1]} features  "
          f"(normalize={normalize_method})")
    return X, sample_names, feature_names


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare a matrix for clustering.")
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--normalize", choices=["none", "zscore", "minmax", "robust"],
                        default="zscore")
    parser.add_argument("--impute", choices=["none", "median", "mean"], default="median")
    parser.add_argument("--transpose", action="store_true")
    parser.add_argument("--min-variance", type=float, default=1e-10)
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args()

    X, samples, features = load_and_prepare_data(
        args.input,
        normalize_method=args.normalize,
        impute_method=args.impute,
        transpose=args.transpose,
        min_variance=args.min_variance,
    )

    if args.output is not None:
        df = pd.DataFrame(X, index=samples, columns=features)
        df.to_csv(args.output)
        print(f"✓ wrote prepared matrix to {args.output}")


if __name__ == "__main__":
    main()
