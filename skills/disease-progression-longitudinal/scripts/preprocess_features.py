"""Normalize, batch-correct, and variance-filter a feature matrix.

Library script — exposes `preprocess_omics(data, metadata, ...)` and
`select_variable_features(data, top_k)`. Used internally by
`load_and_preprocess.py`.
"""

from __future__ import annotations

import sys
from typing import Optional

try:
    import numpy as np
    import pandas as pd
    from sklearn.preprocessing import StandardScaler, QuantileTransformer
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy scikit-learn")


def preprocess_omics(data: pd.DataFrame,
                     metadata: pd.DataFrame,
                     data_type: str = "rnaseq",
                     normalization: str = "log_cpm",
                     batch_correction: bool = False,
                     batch_column: Optional[str] = None,
                     filter_low_variance: bool = True,
                     variance_threshold: float = 0.1,
                     handle_missing: str = "drop") -> pd.DataFrame:
    """Run the standard preprocessing pipeline for one omics type.

    Args:
        data: features x samples matrix
        metadata: sample metadata with `sample_id` and optionally `batch`
        data_type: 'rnaseq' | 'proteomics' | 'metabolomics' | 'clinical'
        normalization: 'log_cpm' | 'log2' | 'zscore' | 'quantile' | 'vst'
        batch_correction: apply ComBat (requires R + sva, via subprocess)
        batch_column: metadata column carrying batch labels
        filter_low_variance: drop features with variance below threshold
        variance_threshold: variance threshold for filtering
        handle_missing: 'drop' | 'impute' | 'none'

    Returns:
        Cleaned features x samples DataFrame.
    """
    df = data.copy()

    if handle_missing == "drop":
        df = df.dropna(axis=0, how="any")
    elif handle_missing == "impute":
        from sklearn.impute import KNNImputer
        imputer = KNNImputer(n_neighbors=5)
        df_imputed = imputer.fit_transform(df.values)
        df = pd.DataFrame(df_imputed, index=df.index, columns=df.columns)

    df = _normalize_data(df, normalization=normalization, data_type=data_type)

    if batch_correction:
        if batch_column is None or batch_column not in metadata.columns:
            print(f"  warning: batch_correction requested but '{batch_column}' missing; skipping")
        else:
            df = _batch_correct(df, metadata, batch_column)

    if filter_low_variance:
        df = _filter_variance(df, variance_threshold)

    return df


def _normalize_data(df: pd.DataFrame,
                    normalization: str,
                    data_type: str) -> pd.DataFrame:
    if normalization == "log_cpm":
        col_sums = df.sum(axis=0).replace(0, np.nan)
        cpm = (df.divide(col_sums, axis=1) * 1e6).fillna(0)
        return np.log2(cpm + 1.0)
    if normalization == "log2":
        return np.log2(df.clip(lower=0) + 1.0)
    if normalization == "zscore":
        scaler = StandardScaler()
        z = scaler.fit_transform(df.T.values).T
        return pd.DataFrame(z, index=df.index, columns=df.columns)
    if normalization == "quantile":
        logged = np.log2(df.clip(lower=0) + 1.0)
        qt = QuantileTransformer(output_distribution="normal",
                                 n_quantiles=min(1000, df.shape[1]))
        q = qt.fit_transform(logged.T.values).T
        return pd.DataFrame(q, index=logged.index, columns=logged.columns)
    if normalization == "vst":
        return _vst_approximation(df)
    raise ValueError(f"Unknown normalization: {normalization}")


def _vst_approximation(df: pd.DataFrame) -> pd.DataFrame:
    """Anscombe-style variance-stabilizing approximation for counts."""
    return 2.0 * np.sqrt(df.clip(lower=0) + 3.0 / 8.0)


def _batch_correct(df: pd.DataFrame,
                   metadata: pd.DataFrame,
                   batch_column: str) -> pd.DataFrame:
    """Mean-centered batch correction (lightweight alternative to ComBat).

    Subtracts each batch's mean expression per feature, then adds the global
    mean back. Equivalent to ComBat without the empirical Bayes shrinkage.
    """
    aligned = metadata.set_index("sample_id").loc[df.columns, batch_column]
    out = df.copy()
    global_mean = df.mean(axis=1)
    for batch_label, samples in aligned.groupby(aligned).groups.items():
        batch_mean = df[samples].mean(axis=1)
        adjust = global_mean - batch_mean
        out[samples] = df[samples].add(adjust, axis=0)
    return out


def _filter_variance(df: pd.DataFrame,
                     variance_threshold: float) -> pd.DataFrame:
    variances = df.var(axis=1)
    return df.loc[variances >= variance_threshold]


def select_variable_features(data: pd.DataFrame,
                             top_k: int = 5000) -> pd.DataFrame:
    """Keep the `top_k` highest-variance features."""
    variances = data.var(axis=1).sort_values(ascending=False)
    keep = variances.head(top_k).index
    return data.loc[keep]


def main() -> None:
    print("preprocess_features is a library module — import it from Python.")


if __name__ == "__main__":
    main()
