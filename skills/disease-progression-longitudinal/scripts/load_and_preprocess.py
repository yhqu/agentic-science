"""Load, validate, and preprocess longitudinal patient data.

Single-call wrapper around load_longitudinal_data and preprocess_features.
Also provides demo datasets (GSE128959 bladder cancer or a synthetic cohort).

Example:
    from scripts.load_and_preprocess import load_and_preprocess_data
    data, metadata, stats = load_and_preprocess_data(
        "expression.csv", "metadata.csv", data_type="rnaseq")
"""

from __future__ import annotations

import os
import subprocess
import sys
from typing import Dict, Tuple

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy")

try:
    from .load_longitudinal_data import load_and_validate, summarize_sampling_pattern
    from .preprocess_features import preprocess_omics, select_variable_features
except ImportError:
    from load_longitudinal_data import load_and_validate, summarize_sampling_pattern
    from preprocess_features import preprocess_omics, select_variable_features


def load_and_preprocess_data(data_file: str,
                             metadata_file: str,
                             data_type: str = "rnaseq",
                             min_patients: int = 10,
                             min_timepoints: int = 3,
                             normalization: str = "log_cpm",
                             batch_correction: bool = False,
                             batch_column: str = "batch",
                             filter_low_variance: bool = True,
                             variance_threshold: float = 0.1,
                             max_features: int = 10_000) -> Tuple[pd.DataFrame, pd.DataFrame, Dict]:
    """Load, validate, and preprocess a longitudinal omics dataset end-to-end.

    Args:
        data_file: feature matrix path (features x samples)
        metadata_file: metadata path (sample_id, patient_id, timepoint required)
        data_type: 'rnaseq' | 'proteomics' | 'metabolomics' | 'clinical'
        min_patients: drop the run if cohort smaller than this
        min_timepoints: drop patients with fewer measurements
        normalization: normalization method (see preprocess_features)
        batch_correction: enable batch correction
        batch_column: metadata column carrying batch labels
        filter_low_variance: drop near-constant features
        variance_threshold: variance threshold for the filter
        max_features: hard cap on the most-variable features kept

    Returns:
        (data, metadata, stats) where stats describes the preprocessed cohort.
    """
    print("\n=== Step 1: Load and Preprocess Data ===\n")

    print("Loading data...")
    data, metadata = load_and_validate(
        data_file=data_file,
        metadata_file=metadata_file,
        min_patients=min_patients,
        min_timepoints=min_timepoints,
    )
    print(f"okay loaded {data.shape[0]} features x {data.shape[1]} samples")

    sampling = summarize_sampling_pattern(metadata)
    print(f"\nValidating timepoint structure...")
    print(f"okay {sampling['n_patients']} patients")
    print(f"okay {sampling['mean_timepoints']:.1f} mean timepoints/patient")
    print(f"okay time range: {sampling['time_min']:.1f} - {sampling['time_max']:.1f}")
    print(f"okay sampling pattern: {sampling['sampling_pattern']}")

    print("\nPreprocessing features...")
    data = preprocess_omics(
        data=data, metadata=metadata,
        data_type=data_type,
        normalization=normalization,
        batch_correction=batch_correction,
        batch_column=batch_column,
        filter_low_variance=filter_low_variance,
        variance_threshold=variance_threshold,
    )
    print(f"okay {data.shape[0]} features after filtering")

    if data.shape[0] > max_features:
        print(f"\nKeeping top {max_features} most-variable features...")
        data = select_variable_features(data, top_k=max_features)
        print(f"okay {max_features} kept")

    stats = {
        "n_patients": sampling["n_patients"],
        "n_samples": data.shape[1],
        "n_features_final": data.shape[0],
        "mean_timepoints_per_patient": sampling["mean_timepoints"],
        "time_range": sampling["time_max"] - sampling["time_min"],
        "sampling_pattern": sampling["sampling_pattern"],
        "data_type": data_type,
        "normalization": normalization,
        "batch_corrected": batch_correction,
    }
    print("\n" + "=" * 50)
    print("okay Data loaded and preprocessed successfully!")
    print("=" * 50 + "\n")
    return data, metadata, stats


def load_example_data(dataset: str = "gse128959") -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Demo dataset loader.

    Args:
        dataset: 'gse128959' (bladder cancer, R+sva needed) or 'synthetic'.

    Returns:
        (data, metadata) ready to feed into load_and_preprocess_data via CSV.
    """
    if dataset == "gse128959":
        return _load_gse128959()
    if dataset == "synthetic":
        return _load_synthetic()
    raise ValueError(f"Unknown dataset: {dataset}. Use 'gse128959' or 'synthetic'.")


def _load_gse128959() -> Tuple[pd.DataFrame, pd.DataFrame]:
    print("\n=== Loading GSE128959 bladder cancer dataset ===\n")
    here = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(here, "..", "data")
    os.makedirs(data_dir, exist_ok=True)
    expr_path = os.path.join(data_dir, "gse128959_expression.csv")
    meta_path = os.path.join(data_dir, "gse128959_metadata.csv")

    if not (os.path.exists(expr_path) and os.path.exists(meta_path)):
        r_script = os.path.join(here, "load_gse128959.R")
        if not os.path.exists(r_script):
            print("R preprocessing script not found; using synthetic data.")
            return _load_synthetic()
        print("Running R preprocessing (ComBat batch correction)...")
        try:
            res = subprocess.run(
                ["Rscript", r_script, os.path.abspath(data_dir)],
                capture_output=True, text=True, timeout=300,
            )
            if res.returncode != 0:
                print(f"R preprocessing failed: {res.stderr[:200]}")
                return _load_synthetic()
        except (FileNotFoundError, subprocess.TimeoutExpired):
            print("R unavailable; falling back to synthetic data.")
            return _load_synthetic()

    data = pd.read_csv(expr_path, index_col=0)
    metadata = pd.read_csv(meta_path)
    print(f"okay loaded {data.shape[0]} features x {data.shape[1]} samples")
    print(f"okay {metadata['patient_id'].nunique()} patients, "
          f"{metadata.groupby('patient_id').size().mean():.1f} mean timepoints\n")
    return data, metadata


def _load_synthetic() -> Tuple[pd.DataFrame, pd.DataFrame]:
    print("\n=== Loading synthetic longitudinal dataset ===\n")
    print("(15 patients x 5 timepoints x 1000 features)")
    rng = np.random.default_rng(42)

    patients = [f"Patient_{i:02d}" for i in range(1, 16)]
    timepoints = [0, 1, 3, 6, 12]
    rows = []
    for patient in patients:
        for t in timepoints:
            rows.append({"sample_id": f"{patient}_T{t:02d}",
                          "patient_id": patient,
                          "timepoint": t})
    metadata = pd.DataFrame(rows)

    n_features = 1_000
    n_samples = len(metadata)
    base = rng.standard_normal((n_features, n_samples)) + 10
    t_arr = metadata["timepoint"].values
    progression = t_arr * 0.2
    base[:50, :] += progression           # up-regulated along trajectory
    base[50:100, :] -= progression        # down-regulated along trajectory

    feature_names = [f"Gene_{i:04d}" for i in range(n_features)]
    data = pd.DataFrame(base, index=feature_names, columns=metadata["sample_id"])
    print(f"okay loaded {data.shape[0]} features x {data.shape[1]} samples\n")
    return data, metadata


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--demo", choices=["gse128959", "synthetic"],
                        default="synthetic",
                        help="Demo dataset to materialise to disk")
    parser.add_argument("--out-data", default="example_expression.csv")
    parser.add_argument("--out-metadata", default="example_metadata.csv")
    args = parser.parse_args()

    data, metadata = load_example_data(args.demo)
    data.to_csv(args.out_data)
    metadata.to_csv(args.out_metadata, index=False)
    print(f"okay wrote {args.out_data} and {args.out_metadata}")


if __name__ == "__main__":
    main()
