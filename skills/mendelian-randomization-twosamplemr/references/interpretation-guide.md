# Interpreting two-sample MR output

This guide walks through every file produced by `export_all()` and every plot produced by `generate_all_plots()`, and shows how to put them together into a defensible causal claim.

## A six-question decision tree

After the workflow finishes, march down this list before writing anything up.

1. **Is the IVW p-value below 0.05?** If no, you have not detected a causal effect — move on to power considerations, not to interpretation.
2. **Do all four methods (IVW, MR-Egger, weighted median, weighted mode) point in the same direction?** Discordance is a red flag for pleiotropy regardless of significance.
3. **Is Cochran's Q non-significant (p > 0.05)?** Significant Q means individual SNPs disagree more than chance allows; some instruments are probably invalid.
4. **Is the MR-Egger intercept p-value above 0.05?** If significant, directional pleiotropy is present; prefer MR-Egger, weighted median, or MR-PRESSO-corrected IVW over plain IVW.
5. **Is the Steiger direction `TRUE`?** If `FALSE`, the variants explain more outcome variance than exposure variance — strongly suggests reverse causation. For binary outcomes, make sure the R² used the liability-scale correction.
6. **Is the IVW estimate stable under leave-one-out?** If removing a single SNP shifts the estimate by >20%, that SNP is doing most of the lifting — investigate its biology before claiming causality.

Pass all six → strong evidence. Fail one → suggestive evidence requiring discussion. Fail two or more → do not claim causality; the analysis is exploratory.

## Reading `mr_results.csv`

Each row is one MR method. The columns are:

| Column | Meaning |
|---|---|
| `method` | Method name |
| `nsnp` | Number of instruments contributing to that method |
| `b` | Causal estimate on the scale of the outcome |
| `se` | Standard error of `b` |
| `pval` | Two-sided p-value for the null b = 0 |

**Scale of `b`:**

- Continuous → continuous: one unit of genetically-predicted exposure changes the outcome by `b` units.
- Continuous → binary (log-OR scale): a one-unit increase in exposure changes the log-odds of the outcome by `b`; exponentiate for an odds ratio.
- Binary (log-OR) → continuous: a one-log-OR increase in liability changes the outcome by `b` units.
- Binary → binary: log-OR-to-log-OR; both sides need to be on the log-odds scale.

If your exposure is "standardized BMI" or "1 mmol/L LDL", say so — the units of `b` only make sense when the units of the exposure are explicit.

## Reading the sensitivity tables

### `heterogeneity_results.csv` (Cochran's Q)

`Q` is the heterogeneity statistic, `Q_df` its degrees of freedom (typically `nsnp − 1` for IVW and `nsnp − 2` for MR-Egger). `Q_pval > 0.05` means the per-SNP Wald ratios are mutually consistent. A p-value below 0.05 indicates that at least some instruments are acting through a different mechanism. Some heterogeneity is expected even with valid instruments; pair Q with Egger intercept and MR-PRESSO before drawing conclusions.

### `pleiotropy_results.csv` (MR-Egger intercept)

`egger_intercept` should be very close to zero under the null of no directional pleiotropy. A significant intercept (`pval < 0.05`) means the average pleiotropic effect of the instruments on the outcome is non-zero, so IVW is biased. Report the intercept value (not just the p-value) because near-zero intercepts with significant p-values can occur with very precise estimates and may be biologically negligible.

### `directionality_results.csv` (Steiger)

`snp_r2.exposure` and `snp_r2.outcome` are the variance each side explains; `correct_causal_direction = TRUE` means exposure R² > outcome R². The `steiger_pval` is for the difference. For binary outcomes, the default R² uses a quantitative-trait approximation; the workflow will call `get_r_from_lor()` when EAF and case/control counts are present. If they are absent, the Steiger call should be treated as advisory.

### `single_snp_results.csv` and `leaveoneout_results.csv`

`singlesnp` gives a Wald ratio per SNP; useful for forest plots and for spotting SNPs whose effect direction disagrees with IVW. `leaveoneout` recomputes IVW with each SNP removed in turn — any row whose `b` differs from the all-SNP estimate by more than 20% deserves a paragraph.

## Reading the four plots

**Scatter plot.** X = SNP-exposure beta, Y = SNP-outcome beta, lines = each method's slope. Points should hug the lines; visible outliers and lines with conflicting slopes both suggest pleiotropy.

**Forest plot.** Per-SNP Wald ratios with 95% CIs, with combined estimates at the bottom. CIs should mostly cross the combined estimate; runaway SNPs are obvious here.

**Funnel plot.** X = per-SNP estimate, Y = precision (1/SE). A symmetric funnel around the IVW estimate is the null; asymmetry implies directional pleiotropy or small-study bias.

**Leave-one-out plot.** Each row is the IVW estimate with one SNP removed. A flat vertical band means the estimate is robust; a single distant point names an influential SNP.

## Instrument strength

The per-SNP F-statistic, `F = (beta_exposure / se_exposure)^2`, summarises instrument strength. The script reports the mean and minimum and counts SNPs below F = 10 (the classical weak-instrument boundary). Weak instruments bias two-sample MR **toward the null**, so if mean F < 10 and you still find a significant IVW, the true effect is probably larger — but only after fixing the instrument set.

## MR-PRESSO

Triggered automatically when any Q test gives p < 0.05. Three things to read off the output:

- **Global test p-value.** If < 0.05, the instrument set has at least one outlier.
- **Outlier test p-values per SNP.** Identifies which SNPs are pulling the global test.
- **Outlier-corrected IVW.** Plus a distortion test asking whether removing outliers materially changed the estimate.

MR-PRESSO does not justify dropping SNPs without biological inspection — `APOE`, `FTO`, `ABO`, and the HLA region recur as pleiotropic loci and deserve a sentence either way.

## What to do when methods disagree

**Weighted mode is non-significant, others are significant.** Likely a power issue (weighted mode has wide confidence intervals). Report explicitly. Do not omit weighted mode just because it disagrees on significance.

**Weighted mode points the opposite way.** Stronger concern — suggests the plurality of instruments may act through a different mechanism. Investigate single-SNP estimates; do not claim causality from IVW alone.

**MR-Egger slope flips the IVW direction.** Look at the Egger intercept p-value — if it's significant, you have directional pleiotropy and IVW is biased. The MR-Egger slope estimate has wide CIs; do not over-interpret a non-significant flip.

**IVW vs MR-PRESSO-corrected IVW differ substantially.** Report both. The corrected estimate is your best causal estimate; the difference quantifies the contribution of pleiotropic SNPs.

## Binary outcomes — Steiger gotcha

Two-sample MR for binary outcomes is reported on the log-odds scale. The default Steiger R² treats the outcome as quantitative, so for low-prevalence diseases the outcome R² is severely underestimated and `correct_causal_direction` is almost always `TRUE` even when it shouldn't be. The workflow detects this case and invokes `get_r_from_lor(lor, af, ncase, ncontrol, prevalence)` if the required columns are present. If they are missing, the report annotates the Steiger row as approximate; treat the direction call as advisory only.

## Seven worked scenarios

**Scenario 1 — clean causal effect.** IVW p < 1e-3, all methods concordant, Q p > 0.1, Egger intercept p > 0.5, Steiger correct, LOO stable. Strong evidence; write up confidently.

**Scenario 2 — heterogeneous but consistent.** IVW significant, Q p < 0.05, methods agree, Egger intercept p > 0.05. Pleiotropy is balanced; weighted median provides a more robust estimate. Cite both.

**Scenario 3 — directional pleiotropy.** Egger intercept p < 0.05 and Egger slope differs from IVW. IVW is biased; prefer the Egger slope or MR-PRESSO-corrected IVW. The result is genuinely uncertain.

**Scenario 4 — discordant methods.** IVW positive, Egger negative, intercept p < 0.05. Substantial pleiotropy; do not claim causality. Investigate biology.

**Scenario 5 — driven by one SNP.** LOO drops to non-significance when one SNP is removed. That SNP is the entire signal — name it, characterise its biology, and either drop it (sensitivity analysis) or rely solely on cis-MR with multiple cis instruments.

**Scenario 6 — outliers dominating heterogeneity.** Q p < 1e-10, MR-PRESSO identifies 2–3 outliers, corrected IVW survives. Report both, name the outliers, characterise their biology (APOE is a classic culprit for lipid MR).

**Scenario 7 — weighted mode disagrees on significance only.** IVW and weighted median significant and concordant, weighted mode non-significant but pointing the same way. Likely a power issue; mention the concordance of direction; cite the weighted-mode estimate as the most conservative.

## Caveats worth quoting

- MR estimates the effect of **lifelong genetically-predicted** differences, not the effect of a hypothetical pharmacological intervention. Effect sizes from MR and clinical trials need not agree numerically even when both are valid.
- Results are population-specific; cross-ancestry transport requires careful instrument re-derivation.
- Standard MR assumes linearity; non-linear MR requires individual-level data and stratified instruments.
- Winner's curse inflates instrument effects if the instruments were discovered in the same data used for estimation.
- Sample overlap between exposure and outcome GWAS biases the estimate toward the observational correlation. The cleanest design uses non-overlapping cohorts.
- MR cannot distinguish two closely related traits whose instruments overlap (BMI vs waist-hip ratio is the canonical example).
