# Cox Proportional Hazards Regression Guide

A practical guide to interpreting the Cox model that `basic_workflow.R` fits — HRs, the proportional-hazards assumption, the automatic collinearity triage, and the failure modes you should know how to spot.

## The model in one line

The Cox PH model fits

`h(t | X) = h_0(t) * exp(β_1 X_1 + ... + β_p X_p)`

where `h_0(t)` is an unspecified baseline hazard. `exp(β_i)` is the HR for covariate `X_i` — a multiplicative effect on the hazard, constant across time under the PH assumption.

## Reading hazard ratios

| HR | Direction | Example |
|----|-----------|---------|
| > 1 | Higher hazard (worse prognosis) | HR = 1.5 → 50% relative increase in hazard per unit |
| = 1 | No association | Covariate is not prognostic |
| < 1 | Lower hazard (protective) | HR = 0.7 → 30% relative decrease in hazard per unit |

If the 95% CI for the HR straddles 1.0, the effect is not significant at α = 0.05.

For categorical covariates, each row in `cox_coefficients.csv` is the HR comparing one level to the reference level — for example, `stageStage IV` with HR = 3.2 means Stage IV has a 3.2× hazard of the reference stage.

## Automatic covariate selection

When `covariates = NULL`, `fit_cox_model()` auto-selects from the columns of the clinical table:

1. Excludes the time, event, `sample_id`, and `risk_group` columns.
2. Keeps columns with at least 80% non-missing data.
3. Keeps columns with more than one unique value and fewer than 90% unique values (filters out IDs).
4. Drops factor columns whose smallest level has fewer than 5 observations — these cause quasi-separation and inflate standard errors.

If the full-model fit fails to converge, the script retries each candidate covariate individually and keeps those that fit. Any column dropped at any stage is recorded in `result$dropped_covariates` together with the reason.

To set the covariates explicitly:

```r
result <- run_survival_analysis(data,
                                covariates = c("age", "stage", "mol_subtype"))
```

## Concordance (C-index)

The c-index measures discrimination: the probability that, for a random concordant pair of patients, the one with the higher predicted risk has the earlier event.

| c-index | Interpretation |
|---------|----------------|
| 0.5 | Random; no discrimination |
| 0.6–0.7 | Poor to moderate |
| 0.7–0.8 | Good |
| 0.8–0.9 | Very good |
| > 0.9 | Excellent — verify it isn't overfit |

**Always pair the c-index with EPV.** If events-per-variable (`result$epv`) is below 10, the c-index is optimistically biased and should be reported with that caveat — never described as "good" in isolation.

## Proportional hazards assumption

The model assumes the HR between any two patients is time-invariant. `cox.zph()` builds scaled Schoenfeld residuals and tests for a time trend:

- Global p < 0.05 → at least one covariate's effect changes with time.
- Per-covariate p < 0.05 → that specific covariate violates PH.

What to do when PH is violated:

1. **Stratify** — move the offending variable inside `strata()` in the formula. You lose its HR but gain a stratum-specific baseline hazard.
2. **Time-varying coefficients** — fit separate effects in distinct time windows (`tt()` in `coxph`).
3. **Acknowledge and proceed** — for mild violations (`p` near 0.05), report the time-averaged HR with an explicit caveat.

The pipeline flags violations in the markdown report and in `result$ph_test`. On the forest plot, add a one-line note in the figure caption indicating the time-averaged interpretation.

## Collinearity triage (automated)

`fit_cox_model()` runs two collinearity checks before fitting:

- **Derived numeric → categorical pairs.** If a numeric column's name is a prefix of a categorical column's name (e.g., `age` → `age_group`), the derived categorical is dropped.
- **Cramér's V for categorical pairs.** For every pair of categorical covariates, compute Cramér's V from the χ² contingency statistic. Pairs with V > 0.7 are flagged collinear; the variable with more factor levels (the more specific one) is dropped. The intuition: `her2_status` and `mol_subtype` carry overlapping information; `mol_subtype` is more informative, so `her2_status` goes.

Dropped variables and their reasons live in `result$dropped_covariates`. Report them in the methods section.

## Reference group selection (automated)

For every factor covariate, the largest level becomes the reference. Why:

- Wide CIs come from sparse reference groups.
- Stable HRs come from common references.

If the largest level still has fewer than 50 patients, the pipeline emits a warning. Record this in `result$reference_levels` and call out small references in the methods text.

## Common pitfalls

- **Multicollinearity.** Highly correlated covariates inflate standard errors. The automatic Cramér's V check catches categorical pairs (V > 0.7). Derived numeric/categorical pairs are also auto-detected.
- **Overfitting.** Aim for EPV ≥ 10. Below that, c-index is optimistically biased — say so.
- **Small reference groups.** HRs are unstable when the reference category has few patients or events.
- **Informative censoring.** If patients drop out for reasons related to the outcome, both KM and Cox estimates are biased. There is no general fix — diagnose by inspecting censoring time distributions per covariate.
- **Informative missingness.** If patients with missing covariate values have a different event rate than those without, the model is subject to selection bias. The workflow runs a Fisher exact test per missing-heavy covariate and stores results in `result$diagnostics$missing_assessment`. If `informative = TRUE`, raise it prominently in the report.
- **Competing risks.** Standard Cox treats other-cause death as censoring, which can overstate the cumulative incidence of the event of interest. Consider a Fine–Gray subdistribution hazard model when competing risks dominate.
