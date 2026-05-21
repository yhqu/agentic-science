# Method Comparison

A side-by-side of TimeAx vs. LMM vs. HMM on the dimensions that decide which is appropriate for a given study.

## Quick decision tree

```
Are sampling intervals roughly uniform across patients?
├── yes → are you reporting a per-feature slope with CI?
│   ├── yes → LMM
│   └── no  → does the literature treat disease as discrete stages?
│            ├── yes → HMM
│            └── no  → TimeAx
└── no  → TimeAx
```

## Inputs and assumptions

| Property | TimeAx | LMM | HMM |
|----------|--------|-----|-----|
| Trajectory shape | Continuous, smooth | Continuous, polynomial | Discrete states |
| Sampling regularity | Irregular OK | Regular preferred | Regular preferred |
| Min patients | 10 (20+ better) | 6 (10+ better) | 10 (per-state >= 5) |
| Min timepoints / patient | 3 | 2 | 3 |
| Handles missing | Yes (alignment) | Yes (REML) | Yes (Viterbi) |
| Positive-value requirement | Yes (ratio mode) | No | No |
| Output | Pseudotime in [0, 1] | β with CI; rescaled time | State + state-index pseudotime |

## What you get back

Every backend returns the same `results` dict shape so downstream plotting and exports do not change:

```
{
    'pseudotime':           pd.Series,        # per-sample, named 'pseudotime'
    'trajectory_features':  pd.DataFrame,     # features with q < FDR
    'model':                object,           # backend-specific model state
    'robustness_score':     float | None,
    'monotonicity_score':   float | None,
    'method':               'timeax' | 'lmm' | 'hmm',
    'feature_stats':        pd.DataFrame,     # every feature tested
    'n_trajectory_features': int,
    'r_plot_files':         list[str],
    'seed_features':        list[str]
}
```

## Speed and memory

- **TimeAx.** O(`n_iterations` × `n_samples`^2). 100 × 84 takes ~30 s on a laptop. Memory dominated by the seed × sample alignment matrices — about 0.5 GB for a 17 K-feature dataset.
- **LMM.** O(features × MLE iterations). 17 K features × 2 ms per fit ≈ 35 s. Negligible memory beyond the input matrix.
- **HMM.** O(features × samples × `k` × Baum-Welch iterations). With `k = 4`, ~10 s for the same dataset.

In a tight loop, LMM is usually the slowest backend; HMM is the fastest. For repeated cross-validation runs across patient leave-out, prefer HMM if it matches the biology.

## Validation expectations

| Backend | Internal validation |
|---------|---------------------|
| TimeAx | Within-patient monotonicity > 0.5; LOO pseudotime Spearman > 0.9 |
| LMM | Likelihood ratio test of slope; AIC vs. intercept-only |
| HMM | BIC sweep over `k`; Rand index ≥ 0.7 across `random_state` |

All three should also be validated externally against a clinical staging or biomarker — see `validation_framework.md`.

## Mixing methods

You can run TimeAx for the consensus pseudotime, then fit an LMM on the residuals to get per-feature slope CIs:

```python
res = run_trajectory_analysis(data, metadata, method='timeax')
pseudotime = res['pseudotime']
metadata['pt'] = pseudotime.values
# Now feed pt into LMM as a fixed effect with patient_id as random intercept
```

This pattern is useful when reviewers want both a clean pseudotime ordering (TimeAx) and slope estimates with CI (LMM).
