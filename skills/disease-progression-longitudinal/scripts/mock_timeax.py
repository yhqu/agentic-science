"""Mock TimeAx backend for tests and environments without R installed.

Implements the same return contract as the real R wrapper so the rest of the
pipeline can be exercised end-to-end. The pseudotime is derived from a PCA on
seed features with high within-patient temporal correlation. Not for science.
"""

from __future__ import annotations

import sys
from typing import Dict, Tuple

try:
    import numpy as np
    import pandas as pd
    from scipy.stats import spearmanr
    from sklearn.decomposition import PCA
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy scipy scikit-learn")


class MockTimeAxModel:
    """Minimal stand-in for the real TimeAx model object."""

    def __init__(self,
                 seed_features: list,
                 consensus_pseudotime: np.ndarray,
                 robustness: float):
        self.seed_features = seed_features
        self.consensus_pseudotime = consensus_pseudotime
        self.robustness = robustness
        n = max(len(seed_features), 1)
        self.feature_importance = {f: 1.0 / n for f in seed_features}

    def predict(self, data: pd.DataFrame) -> np.ndarray:
        rng = np.random.default_rng(0)
        return rng.uniform(0, 1, size=data.shape[1])


def run_mock_timeax(data: pd.DataFrame,
                    metadata: pd.DataFrame,
                    patient_column: str = "patient_id",
                    time_column: str = "timepoint",
                    n_iterations: int = 100,
                    n_seeds: int = 50,
                    random_state: int = 42) -> Tuple[MockTimeAxModel, Dict]:
    """Run a synthetic stand-in for TimeAx alignment.

    Args:
        data: features x samples DataFrame
        metadata: sample metadata aligned to data columns
        patient_column: column carrying patient identifiers
        time_column: column carrying numeric timepoints
        n_iterations: not used; accepted for signature parity
        n_seeds: target number of seed features
        random_state: deterministic seed

    Returns:
        (model, results) with the same keys the real wrapper produces.
    """
    rng = np.random.default_rng(random_state)
    samples = list(data.columns)
    metadata = metadata.set_index("sample_id").loc[samples].reset_index()

    seed_features = _pick_seed_features(
        data, metadata, patient_column, time_column, n_seeds)

    sub = data.loc[seed_features].copy()
    sub = sub.subtract(sub.mean(axis=1), axis=0)
    pca = PCA(n_components=1, random_state=random_state)
    pseudotime_raw = pca.fit_transform(sub.T.values).ravel()
    pt_range = pseudotime_raw.max() - pseudotime_raw.min()
    pseudotime = (pseudotime_raw - pseudotime_raw.min()) / pt_range if pt_range > 0 else pseudotime_raw

    if _direction_negative(metadata[time_column].values, pseudotime):
        pseudotime = 1.0 - pseudotime

    monotonicity = _mean_within_patient_monotonicity(
        pseudotime, metadata, patient_column, time_column)

    robustness = float(np.clip(0.6 + 0.3 * monotonicity + rng.normal(0, 0.05), 0, 1))

    model = MockTimeAxModel(seed_features=seed_features,
                             consensus_pseudotime=pseudotime,
                             robustness=robustness)

    results = {
        "pseudotime": pseudotime,
        "pseudotime_index": samples,
        "monotonicity": monotonicity,
        "robustness": robustness,
        "seed_features": seed_features,
        "n_iterations_used": n_iterations,
        "ratio_mode": bool((data >= 0).all().all()),
        "r_plot_files": [],
        "is_mock": True,
    }
    return model, results


def _pick_seed_features(data: pd.DataFrame,
                        metadata: pd.DataFrame,
                        patient_column: str,
                        time_column: str,
                        n_seeds: int) -> list:
    """Pick features whose absolute Spearman with time is high within patients."""
    scores = []
    times = metadata[time_column].values
    patients = metadata[patient_column].values

    for feature in data.index[:min(2000, len(data.index))]:
        vals = data.loc[feature].values
        per_patient = []
        for pid in np.unique(patients):
            mask = patients == pid
            if mask.sum() < 2:
                continue
            rho, _ = spearmanr(vals[mask], times[mask])
            if not np.isnan(rho):
                per_patient.append(abs(rho))
        if per_patient:
            scores.append((feature, float(np.mean(per_patient))))

    scores.sort(key=lambda kv: kv[1], reverse=True)
    return [f for f, _ in scores[:n_seeds]]


def _direction_negative(time_arr: np.ndarray,
                        pseudotime: np.ndarray) -> bool:
    rho, _ = spearmanr(time_arr, pseudotime)
    return np.isfinite(rho) and rho < 0


def _mean_within_patient_monotonicity(pseudotime: np.ndarray,
                                      metadata: pd.DataFrame,
                                      patient_column: str,
                                      time_column: str) -> float:
    rhos = []
    for pid, idx in metadata.groupby(patient_column).indices.items():
        if len(idx) < 2:
            continue
        rho, _ = spearmanr(pseudotime[idx], metadata.iloc[idx][time_column])
        if np.isfinite(rho):
            rhos.append(abs(rho))
    return float(np.mean(rhos)) if rhos else 0.0


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--n-seeds", type=int, default=50)
    args = parser.parse_args()

    data = pd.read_csv(args.data, index_col=0)
    metadata = pd.read_csv(args.metadata)
    _, results = run_mock_timeax(data, metadata, n_seeds=args.n_seeds)
    print(f"okay mock TimeAx finished")
    print(f"  monotonicity: {results['monotonicity']:.3f}")
    print(f"  seed features: {len(results['seed_features'])}")


if __name__ == "__main__":
    main()
