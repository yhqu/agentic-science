"""Layer-2 clinical concordance helpers for the trajectory pipeline.

Each function compares pseudotime against an external clinical signal
(continuous score, categorical stage, time-to-event outcome, binary
classification target). Use to validate a trajectory before publishing.
"""

from __future__ import annotations

import sys
from typing import Dict, Optional

try:
    import numpy as np
    import pandas as pd
    from scipy.stats import spearmanr, f_oneway
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy scipy")


def correlate_with_clinical_scores(metadata: pd.DataFrame,
                                   pseudotime_column: str = "pseudotime",
                                   score_columns: Optional[list] = None) -> pd.DataFrame:
    """Spearman correlation between pseudotime and each numeric metadata column.

    Args:
        metadata: sample metadata, must contain `pseudotime_column`.
        pseudotime_column: column name carrying pseudotime values.
        score_columns: subset of numeric columns to test; default = all numeric.

    Returns:
        DataFrame with columns: score, n, rho, p_value.
    """
    if pseudotime_column not in metadata.columns:
        raise ValueError(f"Missing column: {pseudotime_column}")
    if score_columns is None:
        score_columns = [c for c in metadata.columns
                         if c != pseudotime_column
                         and pd.api.types.is_numeric_dtype(metadata[c])]
    rows = []
    pt = metadata[pseudotime_column].astype(float).values
    for col in score_columns:
        vals = pd.to_numeric(metadata[col], errors="coerce").values
        keep = ~np.isnan(vals) & ~np.isnan(pt)
        if keep.sum() < 5:
            rows.append({"score": col, "n": int(keep.sum()),
                          "rho": np.nan, "p_value": np.nan})
            continue
        rho, p = spearmanr(pt[keep], vals[keep])
        rows.append({"score": col, "n": int(keep.sum()),
                      "rho": float(rho), "p_value": float(p)})
    return pd.DataFrame(rows).sort_values("p_value")


def compare_by_clinical_stage(metadata: pd.DataFrame,
                              pseudotime_column: str = "pseudotime",
                              stage_column: str = "stage") -> Dict:
    """One-way ANOVA of pseudotime across clinical stages."""
    if stage_column not in metadata.columns:
        raise ValueError(f"Missing column: {stage_column}")
    df = metadata[[pseudotime_column, stage_column]].dropna()
    groups = [df.loc[df[stage_column] == s, pseudotime_column].values
              for s in df[stage_column].unique()]
    groups = [g for g in groups if len(g) >= 2]
    if len(groups) < 2:
        return {"n_groups": len(groups), "f_statistic": np.nan, "p_value": np.nan}
    f, p = f_oneway(*groups)
    summary = (df.groupby(stage_column)[pseudotime_column]
                 .agg(["count", "mean", "std"])
                 .reset_index()
                 .rename(columns={"count": "n"}))
    return {
        "n_groups": len(groups),
        "f_statistic": float(f),
        "p_value": float(p),
        "per_stage": summary,
    }


def survival_analysis(metadata: pd.DataFrame,
                      pseudotime_column: str = "pseudotime",
                      time_column: str = "time_to_event",
                      event_column: str = "event",
                      n_groups: int = 3) -> Dict:
    """Split patients by pseudotime quantiles and run a log-rank test.

    Args:
        metadata: per-sample (or per-patient) table.
        pseudotime_column: column carrying pseudotime values.
        time_column: time-to-event column.
        event_column: 0/1 event indicator.
        n_groups: number of quantile bins (2..4).

    Returns:
        dict with log-rank chi-square, p, group sizes, per-group median time.
    """
    try:
        from lifelines.statistics import multivariate_logrank_test
        from lifelines import KaplanMeierFitter
    except ImportError:
        sys.exit("Install lifelines: pip install lifelines")

    for col in (pseudotime_column, time_column, event_column):
        if col not in metadata.columns:
            raise ValueError(f"Missing column: {col}")
    df = metadata[[pseudotime_column, time_column, event_column]].dropna()
    labels = pd.qcut(df[pseudotime_column], q=n_groups,
                     labels=[f"Q{i + 1}" for i in range(n_groups)])
    df = df.assign(group=labels)

    test = multivariate_logrank_test(df[time_column], df["group"],
                                     df[event_column])
    medians = {}
    for grp, sub in df.groupby("group"):
        kmf = KaplanMeierFitter().fit(sub[time_column], sub[event_column])
        medians[str(grp)] = float(kmf.median_survival_time_)

    return {
        "n_groups": int(n_groups),
        "log_rank_chi_sq": float(test.test_statistic),
        "log_rank_p": float(test.p_value),
        "group_sizes": df["group"].value_counts().to_dict(),
        "median_time_per_group": medians,
    }


def outcome_prediction(features: pd.DataFrame,
                       pseudotime: pd.Series,
                       outcome: pd.Series,
                       test_size: float = 0.3,
                       random_state: int = 42) -> Dict:
    """Train a single-predictor logistic regression on pseudotime.

    Args:
        features: features x samples DataFrame (unused, kept for API parity).
        pseudotime: per-sample pseudotime.
        outcome: per-sample binary outcome (0/1).
        test_size: held-out fraction.
        random_state: reproducibility seed.

    Returns:
        dict with auc_train, auc_test, n_train, n_test, intercept, coef.
    """
    try:
        from sklearn.linear_model import LogisticRegression
        from sklearn.metrics import roc_auc_score
        from sklearn.model_selection import train_test_split
    except ImportError:
        sys.exit("Install scikit-learn: pip install scikit-learn")

    pt = pseudotime.astype(float).values.reshape(-1, 1)
    y = outcome.astype(int).values
    X_tr, X_te, y_tr, y_te = train_test_split(
        pt, y, test_size=test_size, random_state=random_state, stratify=y)
    model = LogisticRegression(max_iter=1000).fit(X_tr, y_tr)
    return {
        "auc_train": float(roc_auc_score(y_tr, model.predict_proba(X_tr)[:, 1])),
        "auc_test":  float(roc_auc_score(y_te, model.predict_proba(X_te)[:, 1])),
        "n_train": int(len(X_tr)),
        "n_test":  int(len(X_te)),
        "intercept": float(model.intercept_[0]),
        "coef": float(model.coef_[0, 0]),
    }


def compute_progression_rate(metadata: pd.DataFrame,
                             pseudotime_column: str = "pseudotime",
                             patient_column: str = "patient_id",
                             time_column: str = "timepoint") -> pd.DataFrame:
    """Per-patient progression rate: pseudotime change per unit real time."""
    rows = []
    for pid, sub in metadata.groupby(patient_column):
        if len(sub) < 2:
            continue
        order = sub.sort_values(time_column)
        dt = order[time_column].max() - order[time_column].min()
        dpt = order[pseudotime_column].max() - order[pseudotime_column].min()
        rows.append({
            "patient_id": pid,
            "n_timepoints": int(len(sub)),
            "delta_time": float(dt),
            "delta_pseudotime": float(dpt),
            "progression_rate": float(dpt / dt) if dt > 0 else np.nan,
        })
    return pd.DataFrame(rows).sort_values("progression_rate")


def validate_trajectory_clinical(metadata: pd.DataFrame,
                                 pseudotime_column: str = "pseudotime") -> Dict:
    """Convenience: run every available clinical concordance check at once."""
    report = {}
    report["score_correlations"] = correlate_with_clinical_scores(
        metadata, pseudotime_column=pseudotime_column)
    if "stage" in metadata.columns:
        report["stage_anova"] = compare_by_clinical_stage(
            metadata, pseudotime_column=pseudotime_column)
    if "time_to_event" in metadata.columns and "event" in metadata.columns:
        try:
            report["survival"] = survival_analysis(metadata,
                                                   pseudotime_column=pseudotime_column)
        except Exception as exc:
            report["survival_error"] = str(exc)
    return report


def main() -> None:
    print("clinical_validation is a library module — import it from Python.")


if __name__ == "__main__":
    main()
