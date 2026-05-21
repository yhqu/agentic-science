# LMM and HMM Alternatives to TimeAx

TimeAx is the default backend, but two alternatives ship with the workflow. Pick the one that matches your sampling structure and the question you're asking.

## Linear Mixed Models (`method='lmm'`)

Linear mixed models fit a fixed effect of time (and any covariates) plus a random effect per patient. They're a good fit when:

- Sampling is **regular** — every patient measured at the same nominal timepoints.
- You want a fixed slope coefficient per feature with confidence intervals.
- The biology is well-modelled as linear (or polynomial) drift across all patients.

### Model form

For feature `i`:

```
y_{ij} = β_0 + β_1 t_j + u_i + ε_{ij}
```

where `u_i ~ N(0, σ_u^2)` is the patient-level random intercept and `ε_{ij} ~ N(0, σ_e^2)` is the residual. The slope `β_1` is the population-average rate of change.

For a quadratic feature, add `β_2 t_j^2`. The pipeline auto-selects the best degree (1–3) via nested likelihood-ratio tests, matching the TimeAx polynomial step.

### Implementation

Backed by `statsmodels.regression.mixed_linear_model.MixedLM` in Python and `lme4::lmer` in R if you need REML estimates. Output structure:

```python
{
    'pseudotime': pd.Series,    # rescaled fitted timepoint per sample
    'feature_stats': pd.DataFrame  # β coefficient, SE, p, q per feature
}
```

### Strengths and weaknesses

- ✅ Interpretable slopes; clean uncertainty quantification.
- ✅ Handles missing single timepoints gracefully.
- ❌ Assumes the same trajectory shape across patients — patient-specific timing differences are wrapped into the random intercept and don't get a pseudotime axis like TimeAx provides.
- ❌ Requires enough patients for the variance components to be identified (≥6 is the practical floor).

## Hidden Markov Models (`method='hmm'`)

HMMs treat disease as a chain of discrete latent stages. Each sample is assigned to one state; transitions between states define progression.

Use HMM when:

- The disease has well-known categorical stages (e.g., I/II/III/IV).
- You want **state assignments** more than a continuous pseudotime.
- Transitions matter — e.g., "fraction of patients who progressed from stage 2 to stage 3 within X years".

### Model form

Backed by `hmmlearn.hmm.GaussianHMM`. The pipeline:

1. Reduces dimensionality with PCA to `n_components ≤ 10` to avoid covariance singularities.
2. Fits a left-to-right `GaussianHMM` (the transition matrix is constrained to upper-triangular so states can only move forward).
3. Returns each sample's most likely state and a pseudotime defined as the expected state index.

### Practical pointers

- Decide the number of states up front. Use clinical staging as the natural choice; otherwise BIC across `k = 2..6` is reasonable.
- The fit is stochastic. Re-run with different seeds (`random_state = 0..9`) and keep the model with highest log-likelihood, then check state stability with the Rand index across runs.
- Output dict matches the TimeAx contract (`pseudotime`, `model`, `feature_stats`) so downstream plotting works unchanged.

## Choosing among the three

| Question | Best backend |
|----------|--------------|
| Irregular sampling, continuous trajectory | TimeAx |
| Regular sampling, want patient-level slope per feature | LMM |
| Discrete clinical stages, transition probabilities matter | HMM |
| Cohort < 10 patients | None of the above — consider simple correlation with observed time |
| Branching trajectories (responders vs. non-responders) | Run TimeAx separately per arm, then compare seed features |

## Falling back gracefully

If you ask for `method='lmm'` or `'hmm'` and the necessary package is missing, the workflow logs a warning and falls back to `_fallback_pseudotime()` (linear scaling of observed timepoints). This keeps the rest of the pipeline running so you can still see plots and report drafts — but the resulting pseudotime carries no extra information beyond the input timepoints.
