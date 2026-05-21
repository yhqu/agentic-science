# MR method reference

Brief theoretical notes on the estimators and tests used in this skill. For a longer treatment, see Sanderson et al. (2022, *Nat Rev Methods Primers*).

## The three IV assumptions

A genetic variant is a valid instrumental variable for exposure X with respect to outcome Y if all three hold:

1. **Relevance.** The variant is associated with X. Operationalised as F-statistic ≥ 10 per SNP and per-SNP genome-wide significance.
2. **Independence.** The variant is independent of all confounders of the X–Y relationship. Cannot be tested directly; supported by random allele assortment at meiosis.
3. **Exclusion restriction.** The variant affects Y only through X. The most fragile assumption; horizontal pleiotropy violates it and biases naive estimators.

MR methods differ in how they relax assumption 3.

## Primary estimators

### Inverse-variance weighted (IVW)

Treats the per-SNP Wald ratios β_Y / β_X as independent estimates of the causal effect and meta-analyses them with weights 1/SE². Two variants of IVW exist:

- **Fixed-effects IVW** — assumes the per-SNP estimates differ only by sampling error. Optimal when all instruments are valid.
- **Random-effects IVW** — allows heterogeneity across SNPs. This is the `TwoSampleMR::mr_ivw_re` default and what the skill returns. Recommended by default because some heterogeneity is the norm.

IVW is unbiased if assumption 3 holds for all instruments **or** if pleiotropy is balanced (mean pleiotropic effect = 0). It is the most efficient method when valid, so almost always serves as the primary estimate.

### MR-Egger regression

Fits a linear regression β_Y = α + β · β_X across instruments, weighted by precision. Relaxes the exclusion restriction by allowing each instrument to have a pleiotropic effect, provided the pleiotropic effect is **independent of the instrument's strength** (the InSIDE assumption).

- The slope β is the causal estimate under InSIDE.
- The intercept α tests for directional pleiotropy; α ≈ 0 (p > 0.05) is consistent with no directional pleiotropy.
- MR-Egger is less efficient than IVW and very sensitive to outliers, so use its slope as a robustness check rather than a primary number unless directional pleiotropy is detected.

### Weighted median

Orders the per-SNP Wald ratios by their inverse-variance weights and takes a weighted median. Consistent if **at least 50% of the weight comes from valid instruments**. More robust to a small number of invalid instruments than IVW, less efficient when all are valid.

### Weighted mode

Identifies the largest cluster of similar Wald ratio estimates (using a smoothed kernel) and returns the cluster centre. Consistent if the **plurality** of instruments — even if less than 50% — identify the same causal effect (the ZEMPA assumption). Most robust, least efficient.

## When each method dominates

| Situation | Best estimator |
|---|---|
| All instruments valid | Fixed-effects IVW |
| Balanced pleiotropy | Random-effects IVW (skill default) |
| Directional pleiotropy with InSIDE | MR-Egger slope |
| Up to 50% invalid instruments | Weighted median |
| Substantial pleiotropy, no InSIDE | Weighted mode |
| Mix of valid + identifiable outliers | MR-PRESSO-corrected IVW |

## Sensitivity tests

### Cochran's Q (heterogeneity)

Tests whether the per-SNP Wald ratios differ more than expected by chance. Q has a chi-squared distribution under the null. Significant Q does not by itself identify which instruments are invalid — it merely says some are. Pair with the Egger intercept and MR-PRESSO outlier test.

### MR-Egger intercept (directional pleiotropy)

The α from MR-Egger regression is a population-average pleiotropic effect. Under the null α = 0; a significant p-value means the average pleiotropic effect is non-zero, so plain IVW is biased.

### MR-PRESSO (outlier-corrected IVW)

Computes the residual sum of squares (RSS) for each SNP under an IVW model, then tests whether the global RSS is larger than expected under the null. If so, individual SNPs are flagged as outliers and an outlier-corrected IVW is computed. The distortion test compares the corrected and uncorrected estimates. Requires the `MRPRESSO` package.

### Steiger directionality

Computes the variance in X explained by the instruments (snp_r2.exposure) and the variance in Y explained by the same instruments (snp_r2.outcome). If exposure R² > outcome R², the proposed causal direction X → Y is consistent with the data. If the inequality flips, reverse causation is a concern. For binary outcomes, the R² must be computed on the liability scale via `get_r_from_lor()`; without that correction, low-prevalence diseases produce false `TRUE` calls.

### Leave-one-out

Recompute the IVW estimate excluding each SNP in turn. The skill flags any SNP whose removal changes the estimate by more than 20%. Such SNPs are not automatically invalid, but they merit individual biological inspection — pleiotropic loci (APOE, FTO, ABO, HLA) recur.

### Single-SNP Wald ratios

The per-SNP estimate β_Y / β_X with SE √((SE_Y²/β_X²) + (β_Y² · SE_X²/β_X⁴)). Used for forest plots and to identify SNPs whose effect direction disagrees with IVW.

## The diagnostic plots

| Plot | Axes | Reads as |
|---|---|---|
| Scatter | β_X on X, β_Y on Y, regression lines per method | Lines should overlap; visible outliers and divergent slopes flag pleiotropy |
| Forest | Per-SNP Wald ratios and combined estimates | CIs that fail to overlap with the combined estimate flag heterogeneity |
| Funnel | Per-SNP estimate on X, precision (1/SE) on Y | Asymmetry suggests directional pleiotropy or small-study bias |
| Leave-one-out | IVW estimate when each SNP is removed | Visible jumps name influential SNPs |

## Evidence framework

**Strong evidence for a causal effect** requires *all* of:

- IVW p < 0.05 with biologically meaningful effect size
- Methods concordant on direction (all four, including weighted mode)
- Cochran's Q p > 0.05 (or MR-PRESSO corrected estimate retains significance)
- MR-Egger intercept p > 0.05
- Steiger direction `TRUE` (with liability-scale R² if outcome is binary)
- LOO estimates within ±20% of the all-SNP estimate
- Mean F-statistic > 10 (no widespread weak-instrument bias)

**Suggestive** = IVW significant + concordant direction with at most one sensitivity flag.

**Insufficient / inconclusive** = any of: discordant directions across methods, significant Egger intercept with discordant Egger slope, Steiger direction wrong, the entire signal comes from a single SNP, mean F < 10.

## Primary references

- Sanderson E, Glymour MM, Holmes MV, Kang H, Morrison J, Munafò MR, Palmer T, Schooling CM, Wallace C, Zhao Q, Davey Smith G. Mendelian randomization. *Nat Rev Methods Primers* 2:6 (2022).
- Burgess S, Davey Smith G, Davies NM, et al. Guidelines for performing Mendelian randomization investigations: update for summer 2023. *Wellcome Open Res* 4:186 (2023).
- Bowden J, Davey Smith G, Burgess S. Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. *Int J Epidemiol* 44(2):512–25 (2015).
- Bowden J, Davey Smith G, Haycock PC, Burgess S. Consistent estimation in MR with some invalid instruments using a weighted median estimator. *Genet Epidemiol* 40(4):304–14 (2016).
- Hartwig FP, Davey Smith G, Bowden J. Robust inference in summary-data MR via the weighted mode estimator. *Int J Epidemiol* 46(6):1985–98 (2017).
- Verbanck M, Chen C-Y, Neale B, Do R. Detection of widespread horizontal pleiotropy in causal relationships inferred from MR between complex traits and diseases — MR-PRESSO. *Nat Genet* 50(5):693–8 (2018).
- Hemani G, Tilling K, Davey Smith G. Orienting the causal relationship between imprecisely measured traits using GWAS summary data — the Steiger test. *PLoS Genet* 13(11):e1007081 (2017).
