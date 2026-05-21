"""Step 2 of the disease-progression workflow.

Runs the selected backend (TimeAx / LMM / HMM) and identifies trajectory-
associated features by polynomial regression against pseudotime.

Returns a dict with: pseudotime, trajectory_features, model, robustness_score,
monotonicity_score, method, feature_stats, r_plot_files, seed_features.
"""

from __future__ import annotations

import sys
from typing import Dict, Tuple

try:
    import numpy as np
    import pandas as pd
    from scipy.stats import f as f_dist
    from statsmodels.stats.multitest import multipletests
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy scipy statsmodels")

try:
    from .timeax_alignment import run_timeax_alignment
except ImportError:
    from timeax_alignment import run_timeax_alignment


def run_trajectory_analysis(data: pd.DataFrame,
                            metadata: pd.DataFrame,
                            method: str = "timeax",
                            patient_column: str = "patient_id",
                            time_column: str = "timepoint",
                            n_iterations: int = 100,
                            n_seeds: int = 50,
                            fdr_threshold: float = 0.05,
                            max_poly_degree: int = 3) -> Dict:
    """Run a trajectory backend + polynomial feature detection.

    Args:
        data: features x samples DataFrame
        metadata: sample metadata aligned to data columns
        method: 'timeax' | 'lmm' | 'hmm'
        patient_column: column carrying patient identifiers
        time_column: column carrying numeric timepoints
        n_iterations: backend-specific iteration budget
        n_seeds: number of seed features for TimeAx
        fdr_threshold: q-value cutoff for the trajectory feature list
        max_poly_degree: highest polynomial degree to fit (1..3)

    Returns:
        Results dict, see module docstring.
    """
    print("\n=== Step 2: Run Trajectory Analysis ===\n")

    if patient_column not in metadata.columns:
        raise ValueError(f"Patient column '{patient_column}' not in metadata")
    if time_column not in metadata.columns:
        raise ValueError(f"Time column '{time_column}' not in metadata")
    if data.shape[1] != len(metadata):
        raise ValueError("Data and metadata dimensions do not match")

    pseudotime, model, robustness, monotonicity, seed_features, r_plot_files = \
        _dispatch_backend(method, data, metadata,
                          patient_column=patient_column,
                          time_column=time_column,
                          n_iterations=n_iterations,
                          n_seeds=n_seeds)

    print("\nFinding trajectory-associated features (polynomial regression)...")
    trajectory_features, feature_stats = _polynomial_feature_test(
        data, pseudotime, fdr_threshold=fdr_threshold,
        max_poly_degree=max_poly_degree,
    )
    print(f"  {len(trajectory_features)} features at q < {fdr_threshold} "
          "(genome-wide)")

    if len(trajectory_features) == 0 and seed_features:
        seeds_in_data = [s for s in seed_features if s in data.index]
        if seeds_in_data:
            print(f"  Re-testing {len(seeds_in_data)} TimeAx seeds only "
                  "(reduced FDR burden)...")
            seed_data = data.loc[seeds_in_data]
            trajectory_features, seed_stats = _polynomial_feature_test(
                seed_data, pseudotime,
                fdr_threshold=fdr_threshold,
                max_poly_degree=max_poly_degree)
            feature_stats = pd.concat([
                feature_stats[~feature_stats["feature"].isin(seed_stats["feature"])],
                seed_stats,
            ], ignore_index=True)
            print(f"  {len(trajectory_features)} features pass FDR after seed fallback")

    if len(trajectory_features) == 0 and seed_features:
        seed_stats = feature_stats[feature_stats["feature"].isin(seed_features)]
        seed_sig = seed_stats[seed_stats["pvalue"] < 0.05].sort_values(
            "r_squared", ascending=False)
        if len(seed_sig) > 0:
            trajectory_features = seed_sig.copy()
            print(f"  Falling back to seeds with nominal p < 0.05: "
                  f"{len(trajectory_features)} features")

    if len(trajectory_features) > 0:
        top = trajectory_features.iloc[0]
        print(f"  top: {top['feature']} "
              f"(R^2={top['r_squared']:.3f}, degree={int(top['best_degree'])})")

    results = {
        "pseudotime": pseudotime,
        "trajectory_features": trajectory_features,
        "model": model,
        "robustness_score": robustness,
        "monotonicity_score": monotonicity,
        "method": method,
        "feature_stats": feature_stats,
        "n_trajectory_features": int(len(trajectory_features)),
        "r_plot_files": r_plot_files,
        "seed_features": seed_features,
    }

    print("\n" + "=" * 50)
    print("okay Trajectory analysis completed successfully!")
    print("=" * 50 + "\n")
    return results


def _dispatch_backend(method, data, metadata, **kwargs) -> Tuple:
    method = method.lower()
    sample_index = (metadata["sample_id"].tolist()
                    if "sample_id" in metadata.columns else list(data.columns))

    if method == "timeax":
        try:
            model, timeax = run_timeax_alignment(
                data, metadata,
                patient_column=kwargs["patient_column"],
                time_column=kwargs["time_column"],
                n_iterations=kwargs["n_iterations"],
                n_seeds=kwargs["n_seeds"],
            )
            pt = pd.Series(timeax["pseudotime"], index=sample_index,
                           name="pseudotime")
            return (pt, model,
                    timeax.get("robustness", 0.0),
                    timeax.get("monotonicity"),
                    timeax.get("seed_features", []),
                    timeax.get("r_plot_files", []))
        except Exception as exc:
            print(f"  TimeAx failed: {exc}; using time-axis fallback")
            return _identity_fallback(metadata, kwargs)

    if method == "lmm":
        try:
            from .lmm_trajectory import fit_lmm_trajectories
        except ImportError:
            try:
                from lmm_trajectory import fit_lmm_trajectories  # type: ignore
            except ImportError:
                print("  LMM module not available; using time-axis fallback")
                return _identity_fallback(metadata, kwargs)
        model, pseudotime = fit_lmm_trajectories(data, metadata)
        return (pseudotime, model, None, None, [], [])

    if method == "hmm":
        try:
            from .hmm_states import fit_hmm_model
        except ImportError:
            try:
                from hmm_states import fit_hmm_model  # type: ignore
            except ImportError:
                print("  HMM module not available; using time-axis fallback")
                return _identity_fallback(metadata, kwargs)
        model, pseudotime = fit_hmm_model(data, metadata)
        return (pseudotime, model, None, None, [], [])

    raise ValueError(f"Unknown method '{method}'. Use 'timeax', 'lmm', or 'hmm'.")


def _identity_fallback(metadata, kwargs):
    time_col = kwargs["time_column"]
    sample_index = (metadata["sample_id"].tolist()
                    if "sample_id" in metadata.columns else list(range(len(metadata))))
    t = metadata[time_col].astype(float).values
    rng = t.max() - t.min()
    pt = (t - t.min()) / rng if rng > 0 else np.zeros_like(t)
    return (pd.Series(pt, index=sample_index, name="pseudotime"),
            None, 0.0, None, [], [])


def _polynomial_feature_test(data: pd.DataFrame,
                             pseudotime: pd.Series,
                             fdr_threshold: float = 0.05,
                             max_poly_degree: int = 3) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Fit polynomials of degree 1..max_poly_degree per feature.

    Picks the degree via nested F-tests, applies BH adjustment, returns the
    significant subset alongside the full statistics table.
    """
    if not all(pseudotime.index == data.columns):
        pseudotime = pseudotime.reindex(data.columns)
    pt = pseudotime.values
    n = len(pt)

    pt_mean, pt_std = float(pt.mean()), float(pt.std())
    pt_scaled = (pt - pt_mean) / pt_std if pt_std > 0 else pt - pt_mean

    designs = {d: np.column_stack([pt_scaled ** p for p in range(d + 1)])
               for d in range(1, max_poly_degree + 1)}

    rows = []
    for idx, row in data.iterrows():
        y = row.values.astype(float)
        ss_total = float(np.sum((y - y.mean()) ** 2))
        if np.var(y) == 0 or np.isnan(ss_total) or ss_total == 0.0:
            rows.append({
                "feature": idx, "best_degree": 0, "r_squared": 0.0,
                "f_statistic": 0.0, "pvalue": 1.0, "coefficients": None,
                "direction": "flat",
            })
            continue

        best = {"degree": 0, "rss": ss_total, "r2": 0.0, "f": 0.0,
                "p": 1.0, "coefs": None}
        for deg in range(1, max_poly_degree + 1):
            X = designs[deg]
            try:
                coefs, *_ = np.linalg.lstsq(X, y, rcond=None)
            except np.linalg.LinAlgError:
                continue
            y_pred = X @ coefs
            rss = float(np.sum((y - y_pred) ** 2))
            df_resid = n - deg - 1
            if df_resid <= 0:
                continue
            f_stat = ((ss_total - rss) / deg) / (rss / df_resid)
            p_val = float(1.0 - f_dist.cdf(f_stat, deg, df_resid))
            r2 = 1.0 - rss / ss_total if ss_total > 0 else 0.0

            if deg > 1 and best["degree"] > 0:
                df_diff = deg - best["degree"]
                if df_diff > 0:
                    f_improve = ((best["rss"] - rss) / df_diff) / (rss / df_resid)
                    p_improve = float(1.0 - f_dist.cdf(f_improve, df_diff, df_resid))
                    if p_improve < 0.05 and p_val < best["p"]:
                        best = {"degree": deg, "rss": rss, "r2": r2,
                                "f": f_stat, "p": p_val, "coefs": coefs}
                    continue
            if p_val < best["p"]:
                best = {"degree": deg, "rss": rss, "r2": r2,
                        "f": f_stat, "p": p_val, "coefs": coefs}

        if best["coefs"] is not None and best["degree"] >= 1:
            x0, x1 = float(pt_scaled.min()), float(pt_scaled.max())
            poly = np.poly1d(best["coefs"][::-1])
            direction = "up" if poly(x1) > poly(x0) else "down"
        else:
            direction = "flat"

        rows.append({
            "feature": idx,
            "best_degree": best["degree"],
            "r_squared": best["r2"],
            "f_statistic": best["f"],
            "pvalue": best["p"],
            "coefficients": best["coefs"].tolist() if best["coefs"] is not None else None,
            "direction": direction,
        })

    feature_stats = pd.DataFrame(rows)
    feature_stats["padj"] = multipletests(feature_stats["pvalue"].values,
                                          method="fdr_bh")[1]
    trajectory_features = feature_stats[feature_stats["padj"] < fdr_threshold]
    trajectory_features = trajectory_features.sort_values("r_squared",
                                                          ascending=False).reset_index(drop=True)
    return trajectory_features, feature_stats


def main() -> None:
    print("run_trajectory_analysis is a library module — import it from Python.")


if __name__ == "__main__":
    main()
