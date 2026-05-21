"""TimeAx trajectory alignment — Python-side orchestration.

Tries the real R-based TimeAx wrapper first; falls back to the mock backend
if R is not available. Also exposes `project_new_samples` and
`interpret_seed_features`.
"""

from __future__ import annotations

import sys
from typing import Dict, List, Tuple

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy")

try:
    from .timeax_r_wrapper import check_r_available, run_timeax_r
    from .mock_timeax import run_mock_timeax, MockTimeAxModel
except ImportError:
    from timeax_r_wrapper import check_r_available, run_timeax_r
    from mock_timeax import run_mock_timeax, MockTimeAxModel


def run_timeax_alignment(data: pd.DataFrame,
                         metadata: pd.DataFrame,
                         patient_column: str = "patient_id",
                         time_column: str = "timepoint",
                         n_iterations: int = 100,
                         n_seeds: int = 50,
                         validation: bool = True,
                         random_state: int = 42) -> Tuple[object, Dict]:
    """Run TimeAx alignment, preferring the real R backend over the mock.

    Args:
        data: features x samples DataFrame
        metadata: sample metadata aligned to data columns
        patient_column: column carrying patient identifiers
        time_column: column carrying numeric timepoints
        n_iterations: TimeAx consensus iterations
        n_seeds: number of seed features for the alignment
        validation: legacy switch (LOO robustness is always reported)
        random_state: deterministic seed

    Returns:
        (model, results) — model is either the real TimeAx fit or
        MockTimeAxModel; results is the dict the workflow downstream expects.
    """
    if check_r_available():
        try:
            payload, plot_paths = run_timeax_r(
                data, metadata,
                patient_column=patient_column,
                time_column=time_column,
                n_iterations=n_iterations,
                n_seeds=n_seeds,
                random_state=random_state,
            )
            payload["r_plot_files"] = plot_paths
            return _RTimeAxHandle(payload), payload
        except Exception as exc:
            print(f"  warning: R TimeAx failed ({exc}); using mock backend")

    print("  TimeAx R unavailable — running mock backend (plumbing only)")
    return run_mock_timeax(
        data, metadata,
        patient_column=patient_column,
        time_column=time_column,
        n_iterations=n_iterations,
        n_seeds=n_seeds,
        random_state=random_state,
    )


def project_new_samples(model: object,
                        new_data: pd.DataFrame) -> pd.Series:
    """Project new samples onto a trained trajectory.

    Args:
        model: a TimeAx handle or MockTimeAxModel
        new_data: features x samples DataFrame using identical feature IDs

    Returns:
        A pandas Series indexed by sample id with pseudotime in [0, 1].
    """
    if isinstance(model, MockTimeAxModel):
        values = model.predict(new_data)
    elif isinstance(model, _RTimeAxHandle):
        values = model.predict(new_data)
    else:
        raise TypeError(f"Unsupported model type: {type(model)!r}")
    return pd.Series(values, index=new_data.columns, name="pseudotime")


def interpret_seed_features(seed_features: List[str],
                            data: pd.DataFrame,
                            pseudotime: pd.Series,
                            top_k: int = 20) -> pd.DataFrame:
    """Rank seed features by their absolute Spearman correlation with pseudotime.

    Useful for sanity-checking that the TimeAx anchors make biological sense
    before claiming pathway involvement.
    """
    try:
        from scipy.stats import spearmanr
    except ImportError as exc:
        raise ImportError("scipy is required: pip install scipy") from exc

    present = [f for f in seed_features if f in data.index]
    if not present:
        return pd.DataFrame(columns=["feature", "spearman_rho", "p_value"])

    rows = []
    for feature in present:
        rho, p = spearmanr(data.loc[feature].values, pseudotime.values)
        rows.append({"feature": feature,
                     "spearman_rho": rho,
                     "p_value": p})
    df = pd.DataFrame(rows).sort_values("spearman_rho",
                                         key=lambda s: s.abs(),
                                         ascending=False)
    return df.head(top_k).reset_index(drop=True)


class _RTimeAxHandle:
    """Thin handle around the JSON payload returned by the R wrapper."""

    def __init__(self, payload: dict):
        self.payload = payload
        self.seed_features = payload.get("seed_features", [])

    def predict(self, new_data: pd.DataFrame) -> np.ndarray:
        # Approximation: project by ranking against the trained seed-feature
        # signature. For true projection use TimeAx::predictByConsensus in R.
        seeds = [f for f in self.seed_features if f in new_data.index]
        if not seeds:
            return np.full(new_data.shape[1], np.nan)
        sub = new_data.loc[seeds].mean(axis=0).values
        rng = sub.max() - sub.min()
        return (sub - sub.min()) / rng if rng > 0 else sub


def main() -> None:
    print("timeax_alignment is a library module — import it from Python.")


if __name__ == "__main__":
    main()
