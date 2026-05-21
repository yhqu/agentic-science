# Risk Stratification Guide

Risk stratification turns a continuous Cox-derived risk score into ordered patient groups. This note covers the four methods exposed by `stratify_risk_groups()` and how to interpret the resulting log-rank statistic.

## Methods at a glance

| Method | Number of groups | Best for |
|--------|------------------|----------|
| `median` (default) | 2 (High / Low) | Balanced groups, simplest interpretation |
| `tertiles` | 3 (Low / Medium / High) | Pulling out an intermediate-risk class with clinical utility |
| `quartiles` | 4 (Q1–Q4) | Dose-response questions — needs ≥10 events per quartile |
| `custom` | User-defined | External cutpoints or validation against a published threshold |

Usage:

```r
# Default — median split
result <- run_survival_analysis(data)

# Tertiles
result <- run_survival_analysis(data, risk_strata_method = "tertiles")

# Quartiles
result <- run_survival_analysis(data, risk_strata_method = "quartiles")

# Custom cutpoints applied to a pre-existing risk column
result <- run_survival_analysis(data,
                                risk_strata_method = "custom",
                                risk_strata_col = "external_risk")
```

## How the risk score is built

1. The Cox model is fit on the patients with complete covariate data: `coxph(Surv(time, event) ~ X1 + X2 + ...)`.
2. The linear predictor `β_1 X_1 + ... + β_p X_p` (no baseline hazard term) is extracted with `predict(model, type = "risk")`. Higher values correspond to higher predicted hazard.
3. Patients are sorted by the linear predictor and split at the requested quantiles.

The score lives in `result$cox$risk_scores`; the group assignment is appended as `result$clinical$risk_group` and exported in `risk_scores.csv`.

## Log-rank test between groups

After splitting, `survdiff()` runs a log-rank test on the resulting groups:

- p < 0.05 → statistically distinguishable survival across the risk classes.
- Combine with a visual inspection of `km_risk_groups.png` — clear vertical separation between curves is what matters clinically.

If groups have similar curves despite a small p (very large cohort), the stratification is statistically real but clinically weak. Conversely, a non-significant test with visible separation often reflects an underpowered cohort.

## Downstream integration

### With `lasso-biomarker-panel`

```r
model <- readRDS("results/survival_model.rds")
risk_scores <- model$cox$risk_scores
# Use risk_scores as a feature, or risk_group as a binary outcome
```

### With `disease-progression-longitudinal`

`clinical_annotated.csv` carries the risk-group column alongside every patient — feed it as a covariate when modelling trajectories.

## Validating a risk stratification

Internal validation:

- Bootstrap the cohort (resample with replacement), recompute the Cox model and risk groups, and check stability of group assignments.
- k-fold cross-validation of the c-index — the workflow doesn't do this by default, but it's straightforward to wrap `coxph()` in `caret::train()` or `rsample::vfold_cv()`.

External validation:

- Apply the same Cox model and quantile cutpoints to an independent cohort. Cohort-specific quantiles will drift; report both same-cutpoint and re-fit performance.

Calibration:

- For each risk group, compare the model's predicted survival (e.g., 5-year survival via `survfit()`) to the observed KM estimate. Large discrepancies signal that the linear-predictor scale is miscalibrated, even if discrimination (c-index) looks fine.

Net reclassification:

- If existing clinical staging already stratifies patients, compute the proportion who would shift to a different risk class under your Cox-based grouping. Net reclassification improvement (NRI) puts a number on it.
