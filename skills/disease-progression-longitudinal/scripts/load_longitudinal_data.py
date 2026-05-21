"""Load and validate longitudinal patient data.

Reads a feature matrix + metadata pair, checks the columns required for
trajectory analysis, and reports the sampling pattern. Designed to be called
from load_and_preprocess.py, but can also be used standalone.

Example:
    python load_longitudinal_data.py --data expr.csv --metadata meta.csv
"""

from __future__ import annotations

import argparse
import os
import sys
from typing import Dict, Tuple

try:
    import pandas as pd
    import numpy as np
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy")


REQUIRED_METADATA_COLS = ("sample_id", "patient_id", "timepoint")


def _read_table(path: str) -> pd.DataFrame:
    if not os.path.exists(path):
        raise FileNotFoundError(f"File not found: {path}")
    if path.endswith((".tsv", ".txt")):
        return pd.read_csv(path, sep="\t")
    if path.endswith((".xls", ".xlsx")):
        return pd.read_excel(path)
    return pd.read_csv(path)


def load_and_validate(data_file: str,
                      metadata_file: str,
                      min_patients: int = 10,
                      min_timepoints: int = 3,
                      data_type: str = "matrix",
                      transpose: bool = False) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load and validate a longitudinal omics dataset.

    Args:
        data_file: Path to the feature matrix (features x samples).
        metadata_file: Path to the sample metadata table.
        min_patients: Reject cohorts with fewer than this many unique patients.
        min_timepoints: Reject patients with fewer than this many measurements.
        data_type: 'matrix' (wide; default) or 'long' (sample/feature/value rows).
        transpose: If True, treat the matrix file as samples x features and flip.

    Returns:
        (data, metadata) as DataFrames, aligned so that columns(data) match
        metadata['sample_id'] entries.
    """
    data = _read_table(data_file)
    metadata = _read_table(metadata_file)

    if data_type == "long":
        if not {"sample_id", "feature", "value"}.issubset(data.columns):
            raise ValueError("Long format requires sample_id, feature, value columns.")
        data = data.pivot(index="feature", columns="sample_id", values="value")
    else:
        if data.columns[0].lower() in {"feature", "gene", "protein", ""}:
            data = data.set_index(data.columns[0])
        else:
            data = data.set_index(data.columns[0])
        if transpose:
            data = data.T

    missing = [c for c in REQUIRED_METADATA_COLS if c not in metadata.columns]
    if missing:
        raise ValueError(f"Metadata is missing required columns: {missing}")

    metadata = metadata.copy()
    metadata["timepoint"] = pd.to_numeric(metadata["timepoint"], errors="coerce")
    if metadata["timepoint"].isna().any():
        raise ValueError("Non-numeric timepoint values present in metadata.")

    common = set(map(str, data.columns)) & set(map(str, metadata["sample_id"]))
    if not common:
        raise ValueError("No sample IDs in common between data and metadata.")
    data = data[list(common)]
    metadata = metadata[metadata["sample_id"].astype(str).isin(common)].reset_index(drop=True)

    metadata, dropped_patients = filter_patients_by_timepoints(metadata, min_timepoints)
    if dropped_patients:
        keep_samples = metadata["sample_id"].astype(str).tolist()
        data = data[keep_samples]

    n_patients = metadata["patient_id"].nunique()
    if n_patients < min_patients:
        raise ValueError(
            f"Only {n_patients} patient(s) meet min_timepoints={min_timepoints}; "
            f"need at least {min_patients}.")

    if (metadata.groupby(["patient_id", "timepoint"]).size() > 1).any():
        raise ValueError("Duplicate (patient_id, timepoint) rows detected in metadata.")

    return data, metadata


def summarize_sampling_pattern(metadata: pd.DataFrame,
                               patient_column: str = "patient_id",
                               time_column: str = "timepoint") -> Dict:
    """Describe how regularly patients were sampled."""
    counts = metadata.groupby(patient_column).size()
    regular = counts.std() < 1.0
    pattern = "regular" if regular else "irregular"
    return {
        "n_patients": int(metadata[patient_column].nunique()),
        "mean_timepoints": float(counts.mean()),
        "min_timepoints": int(counts.min()),
        "max_timepoints": int(counts.max()),
        "time_min": float(metadata[time_column].min()),
        "time_max": float(metadata[time_column].max()),
        "sampling_pattern": pattern,
    }


def filter_patients_by_timepoints(metadata: pd.DataFrame,
                                  min_timepoints: int) -> Tuple[pd.DataFrame, list]:
    """Drop patients with fewer than `min_timepoints` measurements."""
    counts = metadata.groupby("patient_id").size()
    keep = counts[counts >= min_timepoints].index
    dropped = sorted(set(counts.index) - set(keep))
    return metadata[metadata["patient_id"].isin(keep)].reset_index(drop=True), dropped


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", required=True, help="Feature matrix CSV/TSV/Excel")
    p.add_argument("--metadata", required=True, help="Metadata CSV/TSV")
    p.add_argument("--min-patients", type=int, default=10)
    p.add_argument("--min-timepoints", type=int, default=3)
    p.add_argument("--data-type", choices=["matrix", "long"], default="matrix")
    p.add_argument("--transpose", action="store_true")
    args = p.parse_args()

    data, metadata = load_and_validate(
        data_file=args.data,
        metadata_file=args.metadata,
        min_patients=args.min_patients,
        min_timepoints=args.min_timepoints,
        data_type=args.data_type,
        transpose=args.transpose,
    )
    info = summarize_sampling_pattern(metadata)
    print(f"okay loaded: {data.shape[0]} features x {data.shape[1]} samples")
    print(f"okay {info['n_patients']} patients, "
          f"{info['mean_timepoints']:.1f} mean timepoints/patient, "
          f"sampling {info['sampling_pattern']}")


if __name__ == "__main__":
    main()
