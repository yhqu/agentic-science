# Normalization & Imputation Guide

A short decision guide for the two steps that most often determine whether a proteomics differential expression result will reproduce in an independent experiment.

## Picking a normalization method

Inspect `intensity_distribution.png` (the "before" panel) before choosing. The picture tells you which assumption you can defend.

```
Are sample medians clearly offset (vertical shift only)?
├── yes → median centering (safe default)
└── no  → are the distribution shapes themselves different?
         ├── yes → quantile normalization (more aggressive)
         └── no  → does variance grow with intensity?
                  ├── yes → VSN (variance-stabilizing transform)
                  └── no  → median centering (default)
```

### Median centering (default in `basic_workflow.R`)

Subtracts each sample's column median. Implicitly assumes the majority of proteins are unchanged between conditions — true for almost every dataset outside of full proteome remodelling experiments. Preserves distribution shape.

```r
normalization_method <- "median"
```

### Quantile normalization

Forces every sample to share an identical quantile distribution. More aggressive: it will erase a real systemic effect if your biology happens to push most proteins in one direction. Useful when batch effects produce different distribution shapes (multi-plex TMT, mixed instrument acquisitions).

```r
normalization_method <- "quantile"
```

### VSN

Variance-stabilizing normalization (`vsn` Bioconductor package). Particularly effective for LFQ data where variance grows with intensity. Not wired into `basic_workflow.R` by default — add a short branch in the normalization block if you need it.

```r
# add to basic_workflow.R
library(vsn)
protein_matrix <- vsn::justvsn(protein_matrix)
```

## Picking a missing-value imputation method

```
What likely caused the missingness?
├── low abundance (below detection limit) → MinProb (MNAR)
├── random technical failure              → kNN (MAR)
└── unknown                               → MinProb (safer default for MS)
```

### MinProb (default)

Assumes missing values are below the detection limit (Missing Not At Random). Per sample, draws replacements from `rnorm(n, mean = quantile(observed, 0.01), sd = 0.3 * sd(observed))`. This compresses imputed values to the low-intensity tail of each sample.

```r
imputation_method <- "MinProb"
set.seed(2026)   # MinProb is stochastic — pin the seed for reproducibility
```

### kNN

Uses the `impute::impute.knn()` algorithm — replace each missing value with the weighted average across its k nearest non-missing protein neighbours (default k = 10). Best when missing values are scattered, sample-balanced, and not concentrated at the low-intensity end.

```r
imputation_method <- "kNN"
```

## Pre-filtering threshold

| Threshold | Behaviour | Use it when |
|-----------|-----------|-------------|
| >50% missing in **all** conditions | Default; keeps condition-specific proteins | TMT, most LFQ |
| >30% missing in **any** condition | Stringent; only retains well-quantified proteins | Quantitative depth matters more than coverage |
| No filter | Imputes everything | Missingness itself is the biology you're studying |

The default ("all conditions") is asymmetric on purpose: a protein observed in treatment but absent in control may be biologically real, and an aggressive filter would discard it.

## Sanity checks after normalization

1. **Intensity distribution plot.** Sample medians should align; spreads should be comparable.
2. **PCA.** Samples should cluster by `condition`, not by batch or run order.
3. **Sample correlation.** Within-condition correlations should exceed between-condition correlations.

If PCA still clusters by batch after normalization, do not normalize harder. Add the batch covariate to your limma design:

```r
design <- model.matrix(~0 + condition + batch, data = metadata)
```

Or, if you need to keep batch out of the design matrix, pre-correct with `sva::ComBat()` before sourcing the workflow. ComBat is more invasive — it changes downstream variance estimates — so prefer adding batch as a covariate when possible.
