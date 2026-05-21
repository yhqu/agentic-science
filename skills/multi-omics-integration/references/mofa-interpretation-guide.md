# MOFA+ Factor Interpretation Reference

A practical companion to the main skill: how to read variance decomposition, how to follow up on individual factors, and the most common pitfalls.

## Reading a MOFA Model

Each MOFA factor is an independent axis of variation across the integrated dataset. Factors are ordered by total variance explained, so Factor 1 is the dominant axis. Two distinctions matter when looking at the variance heatmap:

- **Shared factor** — substantial R² in 2+ views. Indicates coordinated biology across omics layers, e.g. a mutation that simultaneously shifts gene expression and drug response.
- **View-specific factor** — substantial R² in only one view. May reflect view-specific biology (e.g. mutations not yet propagated to transcriptome) or technical variation unique to that platform.

### Variance Bands

| R² (%) | Interpretation |
|---|---|
| > 10 | Major source of variation in that view. |
| 5–10 | Moderate signal; often biologically meaningful. |
| 1–5 | Minor but possibly real. |
| < 1 | Effectively inactive in that view. |

**Total R² per view** (the bar chart) tells you how much of each view MOFA captured overall. Below ~20% usually signals missed signal — try more factors, additional features per view, or re-checking that the view's units are scale-comparable.

## Downstream Analysis Recipes

### Patient Stratification

```r
factors <- get_factors(model)[[1]]   # samples x factors
set.seed(42)
km <- kmeans(factors[, 1:5], centers = 3)
clusters <- km$cluster
```

For more robust assignment, hand the factor matrix to `bulk-omics-clustering`, which runs hierarchical clustering with cluster-stability sampling.

### Survival Analysis

```r
library(survival)
factors <- get_factors(model)[[1]]
surv_data <- merge(as.data.frame(factors), clinical_data, by = "sample")
fit <- coxph(Surv(time, event) ~ Factor1 + Factor2 + Factor3, data = surv_data)
summary(fit)
```

When a factor has a non-zero coefficient, you have a low-dimensional, biologically interpretable risk axis.

### Pathway Enrichment on Top Weights

```r
weights <- get_weights(model, views = "mRNA", as.data.frame = TRUE)
top_f1  <- weights[weights$factor == "Factor1", ]
top_f1  <- top_f1[order(abs(top_f1$value), decreasing = TRUE), ]
top_genes <- top_f1$feature[1:200]
# Hand `top_genes` to functional-enrichment-from-degs or clusterProfiler.
```

### Imputation

MOFA can fill missing values from the learned factor structure:

```r
imputed <- impute(model, views = "all")
```

Useful as a sanity check or to provide complete matrices to downstream tools that cannot handle missingness.

## CLL Example: Known Biology

The CLL demo dataset has a well-characterized factor structure that makes a good calibration:

- **Factor 1** is driven by IGHV mutation status — the dominant axis in CLL. Active in mRNA, methylation, and drug response. Separates patients into the two clinical subtypes.
- **Factor 2** captures trisomy 12 (chromosome 12 gain). Active primarily in mRNA and methylation.
- **Factor 3** carries drug-response heterogeneity beyond IGHV status.

If your CLL run produces these three factors as the top-three, you are recapitulating known biology and the model is healthy.

## Choosing Number of Factors

| Setting | Recommendation |
|---|---|
| Default | 15 (MOFA auto-drops factors below 1% variance). |
| Small dataset (< 50 samples) | 5–10. |
| Large dataset (> 500 samples) | 15–25. |
| Many views (> 5) | Increase factors proportionally. |

Over-specifying is safer than under-specifying because MOFA prunes inactive factors. Under-specifying loses signal you cannot recover after the fact.

## Common Pitfalls

1. **Unscaled views.** Always use `scale_views = TRUE` when views have different magnitudes (RNA counts vs methylation β). Without scaling, the high-variance view dominates.
2. **Binary data mis-specified.** Mutation 0/1 matrices need `bernoulli`. The workflow auto-detects; verify if a "Mutations" view shows zero R² across all factors.
3. **Too few overlapping samples.** MOFA tolerates missingness, but factors are most reliable when at least ~50% of samples are shared between any two views.
4. **Ignoring factor correlations.** Factors should be (almost) uncorrelated; persistent |r| > 0.3 between factors indicates under-converged training. Re-run with `convergence_mode = "slow"` and `maxiter = 5000`.
5. **Over-interpreting low-R² factors.** Factors explaining < 1% total variance are mostly noise. Focus interpretation on factors with clear signal in the heatmap.
6. **Methylation as Bernoulli.** β values are in (0, 1) but they are not Bernoulli draws — model them as Gaussian (after logit transformation if you want symmetric tails).
7. **Re-using a model after refit.** Saving and reloading the `mofa_model.rds` is safe. Re-training with a different seed will produce factor permutations — re-run downstream code accordingly.

## References

- Argelaguet R, et al. **MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data.** *Genome Biology* (2020) 21:111. doi:10.1186/s13059-020-02015-1
- Argelaguet R, et al. **Multi-Omics Factor Analysis — a framework for unsupervised integration of multi-omics data sets.** *Molecular Systems Biology* (2018) 14:e8124. doi:10.15252/msb.20178124
- Velten B, et al. **Identifying temporal and spatial patterns of variation from multi-modal data using MEFISTO.** *Nature Methods* (2022) 19:179–186. doi:10.1038/s41592-021-01343-9
- MOFA2 tutorials: https://biofam.github.io/MOFA2/tutorials.html
- MOFA2 downstream analysis vignette: https://www.bioconductor.org/packages/release/bioc/vignettes/MOFA2/inst/doc/downstream_analysis.html
