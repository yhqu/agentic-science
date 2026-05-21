# Proteomics DE Analysis Reference

This note documents the moving parts of the limma + DEqMS pipeline: where each step sits in the chain, what assumptions it carries, and how to swap in alternatives without breaking the rest of the workflow.

## Pipeline at a glance

```
PSM table → medianSweeping → protein matrix
           → missingness filter
           → imputation
           → between-sample normalization
           → lmFit → contrasts.fit → eBayes
           → spectraCounteBayes (DEqMS PSM-count moderation)
           → results table
```

Each arrow is a contract. PSM aggregation produces a protein matrix on a log2 scale with NAs where no PSM was observed. Filtering, imputation, and normalization preserve that scale. limma assumes log-scale, approximately Gaussian residuals. DEqMS only needs `fit$count` populated with PSM tallies before `spectraCounteBayes()`.

## Why DEqMS rather than plain limma

Plain limma's `eBayes()` shrinks every protein's variance estimate toward a single common prior. That is fine for microarray data, where every probe has the same precision, but it overstates significance for proteins seen in only one or two PSMs and understates it for proteins observed in dozens. DEqMS replaces the constant prior with a trend: prior variance is fit as a function of `log2(PSM count)`, so deeply quantified proteins get a tighter null distribution and singly observed ones get a looser one.

Practical effect on the results table:

| Column | Source | Use it? |
|--------|--------|---------|
| `logFC` | limma | yes — fold change is unchanged |
| `AveExpr` | limma | yes — average log2 intensity |
| `t` / `P.Value` / `adj.P.Val` | limma `eBayes` | only for comparison |
| `sca.t` / `sca.P.Value` / `sca.adj.pval` | DEqMS `spectraCounteBayes` | **report these** |
| `count` | DEqMS — PSM tally | sanity check the trend |

If `sca.adj.pval` differs sharply from `adj.P.Val` for a protein, look at its `count`. Strong disagreement on a singly observed protein is DEqMS doing its job.

## PSM-to-protein aggregation

`DEqMS::medianSweeping()` operates per spectrum:

1. Log2-transform PSM intensities.
2. Subtract the row median (centering each spectrum to its own profile).
3. Take the column median across all PSMs assigned to a given protein.

The result is a protein × sample matrix of relative log2 abundances. Because the row median is removed before aggregation, the absolute intensity of each PSM is dropped — only its sample-to-sample pattern survives. This trades signal magnitude for robustness to ratio compression and missing values.

If you already start from protein-level intensities (e.g., MaxQuant `LFQ.intensity.*` columns), skip aggregation and feed `protein_matrix` directly. You then have to pass `psm_counts` yourself; without it DEqMS reduces to vanilla limma.

## Design matrices

The default workflow uses a means-parameterized design:

```r
design <- model.matrix(~0 + condition, data = metadata)
colnames(design) <- gsub("^condition", "", colnames(design))
contrast <- makeContrasts("Treatment-Control", levels = design)
```

This is verbose but transparent — every condition has its own column, and contrasts spell out what is being compared.

**Multiple contrasts.** Pass them all to `makeContrasts()` and select with `coef_col` when calling `DEqMS::outputResult()`:

```r
contrasts <- makeContrasts(
    miR372_vs_ctrl = "miR372 - ctrl",
    miR519_vs_ctrl = "miR519 - ctrl",
    miR191_vs_ctrl = "miR191 - ctrl",
    levels = design
)
fit2 <- contrasts.fit(fit1, contrasts)
fit2 <- eBayes(fit2)
fit_deqms <- spectraCounteBayes(fit2)
res_372 <- outputResult(fit_deqms, coef_col = 1)
res_519 <- outputResult(fit_deqms, coef_col = 2)
```

**Paired design.** Add the pairing variable as a fixed effect:

```r
design <- model.matrix(~0 + condition + patient, data = metadata)
```

**Batch correction inside the model.** Same idea — add `+ batch`. This is preferable to ComBat for downstream tests because the DE step retains the original degrees of freedom calculation.

## Missing value handling

### Filter first

Drop proteins with >50% missingness in every condition (the default). The intent is to retain condition-specific proteins (present in treatment, absent in control) while removing technical noise that imputation cannot rescue.

For LFQ data with sparser quantification, a per-condition non-missing fraction of 0.5 is often too strict; 0.33 is a reasonable relaxation.

### Then impute

| Method | Assumes | Best for |
|--------|---------|----------|
| MinProb (default) | Missing because below detection (MNAR) | TMT and LFQ where missingness tracks low abundance |
| kNN (`impute::impute.knn`) | Missing at random (MAR) | Scattered technical dropouts, sample-balanced designs |

MinProb in this workflow draws from `rnorm(n, mean = quantile(observed, 0.01), sd = 0.3 * sd(observed))` per sample. Two consequences:

- It is stochastic — set `set.seed()` before sourcing for byte-identical runs.
- It compresses imputed values into the low-intensity tail. If you visualize the post-imputation matrix you will see a heavy bump at the bottom of each sample.

## Normalization

| Method | Behaviour | Use when |
|--------|-----------|----------|
| `median` (default) | Subtracts the column median from each sample | Most TMT and LFQ; safest default |
| `quantile` | Forces each sample to share a common quantile distribution | Strong systematic distribution drift, e.g. multi-batch TMT |
| `vsn` | Variance-stabilizing transform (not implemented in `basic_workflow.R` — add yourself if needed) | Heteroscedastic LFQ data |

Inspect `intensity_distribution.png`. After normalization, sample medians should align and the spread should be comparable. If quantile normalization erases real biological differences, fall back to median centering and add batch as a covariate instead.

## TMT vs. LFQ

| Feature | TMT | LFQ |
|---------|-----|-----|
| Missingness | 5–15% | 20–50% |
| Pattern | MCAR-ish | MNAR-heavy |
| Recommended imputation | MinProb or kNN | MinProb |
| Aggregation | `medianSweeping` on TMT ratios | `medianSweeping` on log intensities (optional — protein-level intensities work) |
| PSM counts | Usually exported by the search engine | Available from MaxQuant `MS/MS Count` column |

## Interpreting the results

Standard thresholds: `sca.adj.pval < 0.05` and `|log2FC| > 0.58` (≈1.5-fold). Tighter (`< 0.01`, `> 1`) for confirmatory work; looser (`< 0.1`, no fold change cut) for hypothesis generation.

Sanity checks before drawing conclusions:

1. **PCA separation by condition.** If samples cluster by batch or replicate, the DE result is unreliable.
2. **Sample correlation.** Within-condition correlations should exceed between-condition correlations.
3. **Variance vs. PSM trend.** `variance_psm_plot.png` should show a clear monotonic decay. A flat curve means DEqMS gained you very little over plain limma.
4. **Volcano symmetry.** Wildly asymmetric volcanoes can flag normalization or imputation problems.

## Reading user-provided formats

```r
# MaxQuant proteinGroups.txt
mq <- read.delim("proteinGroups.txt", check.names = FALSE)
# typical intensity columns: "LFQ intensity SampleA", "LFQ intensity SampleB", ...
# PSM counts: "MS/MS count" or "Peptides"

# Proteome Discoverer
pd <- read.delim("proteins.txt", check.names = FALSE)
# Abundance columns vary by PD version; search for "Abundance:"

# FragPipe combined_protein.tsv
fp <- read.delim("combined_protein.tsv", check.names = FALSE)
# Intensities live in <sample> Intensity columns

# Generic CSV
mat <- read.csv("protein_intensities.csv", row.names = 1)
# Rows = proteins, columns = samples; supply metadata separately
```

After loading, run `validate_input_data()` from `scripts/load_example_data.R` to confirm sample alignment, replicate counts, and presence of PSM tallies before sourcing the workflow.
