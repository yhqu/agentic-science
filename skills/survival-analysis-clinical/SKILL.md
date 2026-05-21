---
id: "skill_fe5d2429fc6d49bea8c97e31be117556"
name: "survival-analysis-clinical"
display-name: "Clinical Survival & Outcome Analysis"
short-description: "Kaplan-Meier estimation, Cox proportional hazards regression, and risk stratification on clinical time-to-event data. Use when you have time + event columns and want HRs with 95% CI, log-rank-tested risk groups, and survival curves."
category: "clinical"
keywords: "survival, Kaplan-Meier, Cox regression, hazard ratio, proportional hazards, risk stratification, c-index, TCGA"
version: "1.0"
last-updated: "2026-05-20"
---

# Clinical Survival & Outcome Analysis

End-to-end pipeline for time-to-event analysis on clinical and real-world-evidence cohorts: Kaplan-Meier estimates, Cox proportional hazards regression with automatic covariate triage, Schoenfeld-based PH assumption testing, and Cox-linear-predictor risk stratification — all wired into reproducible R scripts.

## When to Use This Skill

Use when you need to:

- ✅ Estimate Kaplan-Meier survival curves (overall and per-stratum) with 95% CI and at-risk tables
- ✅ Quantify prognostic factors as HRs with 95% CI from a Cox model
- ✅ Stratify patients into risk groups using the Cox linear predictor
- ✅ Test the proportional-hazards assumption with scaled Schoenfeld residuals
- ✅ Compare survival across molecular subtypes, treatment arms, or biomarker tiers
- ✅ Produce a publishable forest plot of multi-covariate HRs

Skip this skill for:

- ❌ Selecting a biomarker panel from omics features → `lasso-biomarker-panel`
- ❌ Bulk RNA-seq differential expression → `bulk-rnaseq-counts-to-de-deseq2`
- ❌ Longitudinal trajectory modelling → `disease-progression-longitudinal`
- ❌ Mendelian randomization → `mendelian-randomization-twosamplemr`

## Quick Start

About one minute on the demo dataset (NCCTG lung cancer, ships with `survival`):

```r
source("scripts/load_example_data.R")
data <- load_example_data(dataset = "lung")

source("scripts/basic_workflow.R")
result <- run_survival_analysis(data)

source("scripts/survival_plots.R")
generate_all_plots(result, output_dir = "results")

source("scripts/export_results.R")
export_all(result, output_dir = "results")
```

The TCGA breast-cancer demo (option `"tcga_brca"`) takes longer on first run because it downloads ~50 MB through `RTCGA.clinical`, but it caches under `data/`.

## Installation

| Package | Version | License | Commercial use | Install command |
|---------|---------|---------|----------------|-----------------|
| survival | ≥3.5 | LGPL (≥2) | yes | `install.packages("survival")` |
| survminer | ≥0.4.9 | GPL (≥2) | yes | `install.packages("survminer")` |
| ggplot2 | ≥3.4 | MIT | yes | `install.packages("ggplot2")` |
| ggprism | ≥1.0.3 | GPL (≥3) | yes | `install.packages("ggprism")` |
| scales | ≥1.2 | MIT | yes | `install.packages("scales")` |
| RTCGA.clinical | ≥20151101 | GPL-2 | yes | `BiocManager::install("RTCGA.clinical")` (optional, TCGA demo only) |
| svglite | ≥2.0 | GPL (≥2) | yes | `install.packages("svglite")` (optional; base R `svg()` is the fallback) |

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("survival", "survminer", "ggplot2", "ggprism", "scales"))
# Optional, only for the TCGA BRCA demo:
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("RTCGA.clinical")
```

## Inputs

**Required.**

- A clinical `data.frame` containing:
  - a numeric time-to-event column (`time_years` is the convention used throughout the pipeline — days or months work too, just stay consistent)
  - a binary event indicator (`0` = censored, `1` = event)
- Minimum cohort size: 50 patients, with at least ~20 events, before Cox estimates start to behave.

**Optional.**

- A stratification column (e.g., `mol_subtype`, treatment arm, biomarker tier).
- Covariates for the Cox model. If none are passed, `fit_cox_model()` auto-selects columns with >80% non-missing values, more than one unique level, and fewer than 90% unique values (drops ID-like columns).
- Pre-computed risk scores from an upstream skill (e.g., `lasso-biomarker-panel`).

**Accepted formats.** CSV/TSV with a header row, or an in-memory `data.frame`. `load_user_data()` will read either if you supply the time and event column names.

## Outputs

**CSV tables.**

- `cox_coefficients.csv` — variable, HR, 95% CI, z, p (one row per non-reference level).
- `risk_scores.csv` — sample_id, Cox linear-predictor risk score, risk group.
- `clinical_annotated.csv` — full clinical table with the added `risk_group` column.
- `survival_summary.csv` — per-risk-group N, events, event rate, median survival with CI and reliability flag.
- `ph_assumption_test.csv` — Schoenfeld residual chi-square, df, and p per covariate, plus the global row.

**RDS analysis object.**

- `survival_model.rds` — load with `model <- readRDS("results/survival_model.rds")` and pass to downstream skills. Contains the KM fits, Cox model, PH test, risk groups, diagnostics (informative-missingness check, follow-up anomaly flag), landmark survival rates, reference levels, dropped covariates, EPV, median follow-up via reverse KM.

**Plots (PNG + SVG, 300 DPI).**

- `km_overall` — overall Kaplan-Meier curve with at-risk table.
- `km_stratified` — stratified KM curves with log-rank p displayed.
- `forest_plot` — HR forest plot with significance stars.
- `km_risk_groups` — survival by Cox-derived risk group, log-rank p.
- `schoenfeld_diagnostics` — Schoenfeld residual diagnostic panels.
- `cumulative_hazard` — overall cumulative hazard curve.

**Reports.**

- `survival_report.md` — markdown report with the methods, landmark rates, Cox table, and PH summary.

## Clarification Questions

⚠️ **CRITICAL: ASK THIS FIRST.**

1. **Demo or your own data?**
   - `"tcga_brca"` — ~1,100 TCGA breast cancer patients with stage, ER/PR/HER2 status, and a derived molecular subtype (downloads ~50 MB once via `RTCGA.clinical`).
   - `"lung"` — NCCTG advanced lung cancer (n = 228), built into the `survival` package, no download.
   - Your own CSV — proceed to Q2/Q3.

2. **Stratification & risk method.** Default strata: `mol_subtype` for TCGA, `sex` for lung. Risk groups: median split (2 groups), tertiles (3), or quartiles (4)?

3. **Column mapping (own data only).** What are the time and event column names? Time units (days/months/years)? Does `1` mean death, relapse, or progression in the event column? Stratification variable? Covariates for the Cox model?

4. **Model scope.** Want to pass an explicit covariate vector (e.g., `c("age", "stage", "mol_subtype")`), or let the auto-selector pick from the columns it considers usable?

## Standard Workflow

Four scripts, four steps. Each prints a verification line on success; if you don't see it, re-run rather than improvising.

**Step 1 — load data.**

```r
source("scripts/load_example_data.R")
data <- load_example_data(dataset = "tcga_brca")     # or "lung"
# or for your own CSV:
# data <- load_user_data("clinical.csv", time_col = "time", event_col = "status",
#                        strata_col = "mol_subtype")
```

**Step 2 — analyse.**

```r
source("scripts/basic_workflow.R")
result <- run_survival_analysis(data)
# Options: risk_strata_method = "tertiles", covariates = c("age", "stage")
```

**Step 3 — plots.**

```r
source("scripts/survival_plots.R")
generate_all_plots(result, output_dir = "results")
```

**Step 4 — exports.**

```r
source("scripts/export_results.R")
export_all(result, output_dir = "results")
```

Expected verification lines in order:

- `okay TCGA BRCA data loaded successfully!` (or lung equivalent)
- `okay Survival analysis completed successfully!`
- `okay All survival plots generated successfully!`
- `=== Export Complete ===`

## When Scripts Fail

1. **Fix and retry** — install a missing package and source the same script again.
2. **Modify in place** — edit `basic_workflow.R` for a custom covariate set or formula; document the change in a comment.
3. **Read as a reference** — adapt a helper function for a one-off variant.
4. **Write from scratch** — only as a last resort. State why the pipeline could not be used.

## Decision Points

- **Risk strata method.** Median (2 groups) is the safe default. Tertiles separate an intermediate-risk class — useful clinically. Quartiles for dose-response questions only when you have enough events per quartile (≥10 each).
- **Reference level selection.** `fit_cox_model()` reslevels every factor covariate to its largest level. Small reference groups (N < 50) produce wide CIs; the script emits a warning and stores the chosen reference in `result$reference_levels`.
- **Median vs. landmark survival.** If the KM curve doesn't cross 50% (upper CI returns `NA`), the median is an extrapolation. Use the landmark rates in `result$landmark_survival` (1-, 3-, 5-year OS by default).
- **Auto-selecting covariates.** Triggers when `covariates = NULL`. Drops columns with >20% missingness, ≤1 unique value, ≥90% unique values, or any factor level with fewer than 5 observations.

## Common Issues

| Symptom | Likely cause | Resolution |
|---------|--------------|------------|
| `No valid covariates found` | All columns are missing-heavy or constant | Pass an explicit `covariates = c(...)` |
| `Cox model failed with all covariates` | Collinearity or non-convergence | Script automatically retries stepwise, keeping covariates that fit in isolation |
| Global PH test p < 0.05 | Time-varying effect on at least one covariate | Inspect Schoenfeld plots; consider `strata()` or time-varying coefficients (see references) |
| Event column has values other than 0/1 | Non-standard encoding (e.g., `survival::lung` uses 1/2) | The loader rescales `lung`; for your own data, recode first |
| `RTCGA.clinical` download fails | Bioconductor mirror or network | Fall back to `dataset = "lung"` or retry with `options(timeout = 600)` |
| SVG export warning | `svglite` missing or system libraries absent | Ignore — script falls back to base R `svg()` |
| KM tail drops steeply with low event rate | Heavy censoring shrinking the at-risk set | Not a bug — report landmark rates instead, the tail is unreliable |
| Median survival reported as `Not reached` | KM never crosses 50% | Use `result$landmark_survival` instead |
| `Reference group for X is 'level' (N=…)` warning | Largest level is still small | Combine sparse levels before fitting, or accept wider CIs |
| EPV < 10 warning | Too many covariates for the available events | Drop covariates or report C-index as "potentially overfitted" |
| Schoenfeld diagnostic plot is blank | Single-covariate model | Normal — `cox.zph()` produces one panel; expand the layout manually if needed |

## Best Practices

- Always cite the C-index from the Cox model, but only call it "good" when EPV ≥ 10.
- If the global PH test fails, flag it prominently on the forest plot and Cox table — HRs are time-averaged effects under violation.
- Quote `q` for adjusted p-values and `p` for raw values consistently in the report text.
- Persist `survival_model.rds` and load it from downstream skills; don't re-run the pipeline.
- Verify no informative-missingness flag in `result$diagnostics$missing_assessment` before reporting Cox HRs as unbiased.

## Suggested Next Steps

1. **Biomarker panel** — use risk scores as a feature or outcome → `lasso-biomarker-panel`.
2. **Pathway enrichment** — if molecular subtypes differ, lift signature genes → `pathway-enrichment`.
3. **Multi-omics integration** — combine clinical and omics → `multi-omics-integration`.
4. **Longitudinal trajectories** — map progression over time → `disease-progression-longitudinal`.
5. **Trial landscape** — see how active programs target the same disease → `clinicaltrials-landscape`.

## Related Skills

| Skill | Relationship | When to combine |
|-------|--------------|-----------------|
| `lasso-biomarker-panel` | Downstream | Use Cox risk scores as features |
| `disease-progression-longitudinal` | Complementary | Trajectory analysis on the same patients |
| `multi-omics-integration` | Upstream | Factor scores → Cox covariates |
| `bulk-rnaseq-counts-to-de-deseq2` | Upstream | DE results inform covariate shortlists |
| `coexpression-network` | Upstream | Module eigengenes as Cox covariates |

## References

- Cox DR. *Regression Models and Life-Tables*. J. R. Stat. Soc. B. 1972;34(2):187–220.
- Kaplan EL, Meier P. *Nonparametric Estimation from Incomplete Observations*. J. Am. Stat. Assoc. 1958;53(282):457–481.
- Therneau TM, Grambsch PM. *Modeling Survival Data: Extending the Cox Model*. Springer, 2000.
- Cancer Genome Atlas Network. *Comprehensive molecular portraits of human breast tumours*. Nature. 2012;490:61–70.
- Loprinzi CL, et al. *Prospective evaluation of prognostic variables from patient-completed questionnaires*. J. Clin. Oncol. 1994;12:601–607.
- Local references:
  - [`references/cox-regression-guide.md`](references/cox-regression-guide.md) — interpreting HRs, EPV, PH violation, collinearity triage.
  - [`references/risk-stratification-guide.md`](references/risk-stratification-guide.md) — splitting on the Cox linear predictor, choosing the number of groups, validation.
