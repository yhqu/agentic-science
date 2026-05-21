---
id: "skill_4325b4680a49406fab3809f104f6bcb9"
name: "multi-omics-integration"
display-name: "Multi-Omics Integration (MOFA+)"
short-description: "Decompose two or more omics layers into interpretable latent factors with MOFA+, identifying shared vs view-specific sources of variation, factor–trait associations, and per-feature weights. Use when you have multiple omics measured on overlapping samples and want a low-dimensional integrated representation."
category: "multi_omics"
keywords: "MOFA, MOFA+, MOFA2, multi-omics integration, factor analysis, latent factors, variance decomposition, CLL, patient stratification, multi-view"
version: "1.0"
last-updated: "2026-05-20"
---

# Multi-Omics Integration (MOFA+)

MOFA+ decomposes 2+ omics layers into a small number of latent factors that capture the dominant axes of variation in the data. Each factor is annotated with the views it is active in, the features that drive it, and (optionally) the clinical variables it tracks — giving you an interpretable handle on cross-omics biology. This skill wraps the four canonical steps (load → train → plot → export) around a CLL multi-omics demonstration dataset and a user-data loader.

## When to Use This Skill

Use when:
- You have **2 or more omics layers** measured on overlapping (not necessarily identical) sample sets — e.g. RNA-seq + proteomics, methylation + mutations, drug response + transcriptomics.
- You want to find **shared sources of variation** across views, not just per-omics axes.
- You need to know **which features drive each factor**, per view.
- You have **incomplete data** (some samples missing from some views). MOFA handles this natively.
- You want **factor scores** to feed into downstream clustering, survival analysis, or biomarker discovery.

Do not use when:
- You only have **one omics layer**. Use `bulk-rnaseq-counts-to-de-deseq2` or `bulk-omics-clustering` instead.
- You need **supervised prediction** with outcome labels — use `lasso-biomarker-panel` or a dedicated classifier.
- You have **single-cell multi-modal data** and want trajectories — MOFA2 supports it, but `scrna-trajectory-inference` is usually a better fit for that question.
- You have **fewer than 10 samples per view**. Factors will be unstable.

## Quick Start

```r
source("scripts/load_example_data.R")
source("scripts/mofa_workflow.R")
source("scripts/mofa_plots.R")
source("scripts/export_results.R")

cll   <- load_cll_data()                                       # demo
model <- run_mofa_analysis(
    data_list = cll$data,
    metadata  = cll$metadata,
    n_factors = 15,
    output_dir = "mofa_results"
)
generate_all_plots(model, output_dir = "mofa_results")
export_all(model, output_dir = "mofa_results")
```

Typical wall time on the CLL example: 5–8 minutes. The first run additionally spends 1–3 minutes setting up the basilisk Python environment.

## Installation

| Package | Version | License | Commercial use | Install command |
|---|---|---|---|---|
| MOFA2 | ≥ 1.12.0 | LGPL-3+ | Permitted | `BiocManager::install("MOFA2")` |
| MOFAdata | ≥ 1.8.0 | Artistic-2.0 | Permitted | `BiocManager::install("MOFAdata")` |
| ComplexHeatmap | ≥ 2.18.0 | MIT | Permitted | `BiocManager::install("ComplexHeatmap")` |
| ggprism | ≥ 1.0.3 | GPL-3+ | Permitted | `install.packages("ggprism")` |
| circlize | ≥ 0.4.15 | MIT | Permitted | `install.packages("circlize")` |
| reshape2 | ≥ 1.4.4 | MIT | Permitted | `install.packages("reshape2")` |
| RColorBrewer | ≥ 1.1 | Apache-2.0 | Permitted | `install.packages("RColorBrewer")` |
| rmarkdown | ≥ 2.25 | GPL-3 | Permitted (optional) | `install.packages("rmarkdown")` |

One-shot install:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("MOFA2", "MOFAdata", "ComplexHeatmap"))
install.packages(c("ggprism", "circlize", "reshape2", "RColorBrewer"))
```

MOFA2 sets up its own Python backend through `basilisk` the first time you train a model. Do not pre-install Python or reticulate manually.

## Inputs

**Required**
- A named list of matrices, one per omics view:
  - Samples as **columns**, features as **rows**.
  - Names match across views for the overlapping samples; the union spans every sample observed in any view.
  - At least 2 views; 10+ samples per view.
  - Binary views (e.g. somatic mutation calls) are detected automatically and modeled with a Bernoulli likelihood.

**Accepted formats**
- R matrices already in memory.
- CSV / TSV files passed through `load_user_data()` (first column = feature names).
- The bundled CLL dataset via `load_cll_data()` (no input needed).

**Optional**
- Sample metadata table with at least a `sample` column matching matrix column names. Used for factor–trait association plots.
- Custom likelihood vector if auto-detection is wrong (e.g. count data should be modeled with `"poisson"`).

## Outputs

Written to `output_dir/` (default `mofa_results/`):

| File | Description |
|---|---|
| `mofa_model.rds` | Trained MOFA model. Load with `readRDS()`. Feeds downstream skills. |
| `mofa_model.hdf5` | MOFA's internal HDF5 representation (intermediate; safe to delete after RDS export). |
| `factor_values.csv` | Per-sample factor scores (samples × factors). |
| `weights_<view>.csv` | Per-feature factor weights for each view (features × factors). |
| `variance_explained_per_factor.csv` | R² per factor per view. |
| `variance_explained_total.csv` | Total R² per view. |
| `top_features_per_factor.csv` | Top 20 features per factor × view combination. |
| `mofa_variance_per_factor.{png,svg}` | Signature MOFA heatmap (factor × view R²). |
| `mofa_total_variance.{png,svg}` | Total R² per view bar chart. |
| `mofa_factor_scatter.{png,svg}` | Factor 1 vs 2, coloured by a clinical variable when available. |
| `mofa_factor_correlation.{png,svg}` | Factor–factor correlation tile plot (should be near-diagonal). |
| `mofa_top_weights.{png,svg}` | Top feature weights per factor × view. |
| `mofa_factor_heatmap.{png,svg}` | ComplexHeatmap of factors × samples with annotations. |
| `mofa_factor_clinical.{png,svg}` | Box plots of factor scores by clinical group (when metadata present). |
| `analysis_report.md` | Markdown summary (always generated). |
| `analysis_report.pdf` | PDF report (when rmarkdown + LaTeX are available). |

**Downstream consumers.** `mofa_model.rds` and `factor_values.csv` are the primary handoffs. Both `bulk-omics-clustering` (clustering on factor scores) and `lasso-biomarker-panel` (feature selection from top-weighted features) consume them directly. The variance and weights CSVs are useful for manual interpretation and supplementary tables.

## Clarification Questions

### 1. Input source ⚠️ CRITICAL: ASK THIS FIRST
Do you have multi-omics matrices ready, or should the workflow demonstrate on the CLL blood cancer dataset (200 patients × 4 omics)?
- Your data: provide a named list of matrices (or paths to CSV/TSV files per view) and an optional metadata file.
- Demo: parameters are tuned for the CLL dataset; skip the rest of the questions.

### 2. Number of factors
- **15** — recommended default; MOFA drops factors that explain less than 1% variance automatically.
- **5–10** — small datasets (<50 samples).
- **20–25** — large datasets (>500 samples) or many views.

### 3. Likelihoods (only when auto-detection seems wrong)
The workflow detects binary views (e.g. mutation 0/1 matrices) and assigns a Bernoulli likelihood. Confirm if you have:
- Count data that should use `"poisson"` (raw RNA-seq counts you do *not* want to scale).
- Beta values (methylation 0–1) — use `"gaussian"` after logit transformation, not `"bernoulli"`.

### 4. Metadata
Do you have a sample metadata table for factor–trait association plots? Provide a CSV/TSV with a `sample` column matching matrix column names and any clinical variables of interest.

## Standard Workflow

The four-script sequence mirrors the API:

1. **Load**
   ```r
   source("scripts/load_example_data.R")
   cll <- load_cll_data()
   # For user data:
   # cll <- load_user_data(
   #     file_paths = list(RNA = "rna.csv", Protein = "protein.csv"),
   #     metadata_path = "metadata.csv"
   # )
   ```
   Verification: `✓ Data loaded successfully!` plus per-view dimensions.

2. **Train MOFA**
   ```r
   source("scripts/mofa_workflow.R")
   model <- run_mofa_analysis(
       data_list = cll$data,
       metadata  = cll$metadata,
       n_factors = 15,
       output_dir = "mofa_results"
   )
   ```
   Verification: `✓ MOFA model trained successfully!` with a per-view R² summary. First run adds ~1–3 min for basilisk; this is normal.

3. **Plot**
   ```r
   source("scripts/mofa_plots.R")
   generate_all_plots(model, output_dir = "mofa_results")
   ```
   Verification: `✓ All plots generated successfully!` with PNG + SVG counts.

4. **Export**
   ```r
   source("scripts/export_results.R")
   export_all(model, output_dir = "mofa_results")
   ```
   Verification: `=== Export Complete ===` with a file inventory.

If you do not see those verification lines, you most likely re-implemented MOFA's API inline. Re-source the scripts and call the entry points.

## When Scripts Fail

1. **Fix and retry (~90%).** Missing dependency or wrong argument; install/correct and re-run.
2. **Modify the script (~5%).** Adjust `mofa_workflow.R` or `mofa_plots.R` directly when behavior must change. Annotate the change.
3. **Use as reference (~4%).** Lift a section, adapt, cite source.
4. **Write from scratch (~1%).** Only if the existing helper truly cannot produce the desired output.

Common failure mode: the basilisk Python environment fails to bootstrap on the first run. Restart R, ensure write permissions to the basilisk cache directory, and retry — do not try to fix Python by hand.

## Decision Points

| Choice | Default | Override when |
|---|---|---|
| `n_factors` | 15 | Drop to 5–10 for tiny datasets; raise to 20–25 for many samples or many views. |
| `convergence_mode` | `"slow"` | `"medium"` for exploratory passes (~2× faster, slightly less stable). |
| `scale_views` | `TRUE` | Leave on whenever views have different scales (RNA counts vs methylation β). Off only when all views are already on the same scale. |
| `seed` | 42 | Change only to verify reproducibility / explore initialization variance. |
| Likelihoods | auto-detected | Override for count data (`"poisson"`) or for methylation that needs Gaussian after logit. |
| `maxiter` | 1000 | Raise to 5000 only when the convergence diagnostic shows the model is still moving at iteration 1000. |

## Interpretation

The variance decomposition heatmap is MOFA's most informative output. Read it first:

| R² (%) | Reading |
|---|---|
| > 10 | Major source of variation in that view. |
| 5–10 | Moderate signal, often biologically meaningful. |
| 1–5 | Minor — interpret with care. |
| < 1 | Effectively inactive in that view. |

Shared vs view-specific factors:
- **Shared** factor — active in 2+ views; usually the most interesting (coordinated cross-omics biology).
- **View-specific** factor — active in one view only; may be technical or genuinely view-specific biology.

Pattern → biological interpretation:
- Factor in mRNA + methylation → epigenetic regulation of transcription.
- Factor in mutations + drug response → genetic determinants of drug sensitivity.
- Factor correlated with clinical subtype → biologically meaningful patient stratification.
- Factor in one view only → view-specific technical or biological variation.

See `references/mofa-interpretation-guide.md` for deeper interpretation, including imputation and survival-analysis recipes.

## Common Issues

| Issue | Cause | Resolution |
|---|---|---|
| basilisk Python env setup slow | First-time Python backend setup | Normal — wait 1–3 minutes. Only happens once per R installation. |
| `run_mofa` hangs at "Training model..." | Training in progress | Normal — 2–5 min on the demo, longer for big data. |
| `py_call_impl` Python error | basilisk environment corrupted | Restart R; rerun. If persistent: `BiocManager::install("MOFA2", force = TRUE)`. |
| Metadata download failed (CLL demo) | EBI FTP unreachable | Demo continues without clinical annotations; factor–trait plots are skipped. |
| No convergence | Too many factors or too few samples | Reduce `n_factors`. Ensure ≥10 samples per view. |
| SVG export warns | Missing svglite/cairo backend | PNG is always written. SVG fallback uses base R `svg()`. |
| Out-of-memory error | Too many features per view | Filter to top 5,000 most variable features per view before training. |
| `samples_metadata(model) <- meta` fails | Metadata row names misaligned | Make sure metadata has a `sample` column and that values match matrix `colnames()`. |
| Factor scores all zero for a view | View was effectively a constant | Check that the view has non-zero variance after centering. |
| Two factors highly correlated (|r| > 0.3) | Model under-converged | Re-run with `convergence_mode = "slow"` and `maxiter = 5000`. |
| Mutation view treated as Gaussian | Auto-detect missed binary nature | Pass `likelihoods = c(Mutations = "bernoulli", ...)` explicitly. |

## Best Practices

- Always run with `scale_views = TRUE` unless every view is already on the same scale.
- Filter each view to the top 5,000–10,000 most variable features before training. MOFA's runtime is roughly linear in total feature count.
- For binary mutation views, do not pre-binarize beyond 0/1 — leave the model to use Bernoulli.
- Sanity check the factor-correlation matrix. Factors should be near-uncorrelated; persistent correlations indicate under-converged training.
- When publishing, report the exact `n_factors`, `convergence_mode`, `seed`, and the dropped-factor count.

## Suggested Next Steps

- **Patient stratification.** Hand the factor scores to `bulk-omics-clustering` (k-means, hierarchical, or NMF) for molecular subtypes.
- **Biomarker selection.** Use `lasso-biomarker-panel` on the top-weighted features of the factor that best separates your clinical groups.
- **Pathway enrichment.** Feed each factor's top mRNA features into `functional-enrichment-from-degs` for GO/Reactome/KEGG annotation.
- **Co-expression networks.** Pipe factor-associated genes into `coexpression-network` to find modules.
- **Survival analysis.** Use factor scores as covariates in Cox regression via `survival-analysis-clinical`.

## Related Skills

| Skill | Relationship |
|---|---|
| `bulk-omics-clustering` | Downstream — cluster on factor scores to define subtypes. |
| `lasso-biomarker-panel` | Downstream — biomarker panels from top factor weights. |
| `disease-progression-longitudinal` | Complementary — trajectory analysis on factor scores over time. |
| `coexpression-network` | Downstream — networks on factor-associated genes. |
| `functional-enrichment-from-degs` | Downstream — pathway enrichment on top factor features. |
| `bulk-rnaseq-counts-to-de-deseq2` | Upstream — DE results can be used as one omics view. |
| `survival-analysis-clinical` | Downstream — survival models using factors as covariates. |

## References

- Argelaguet R, Arnol D, Bredikhin D, Deloro Y, Velten B, Marioni JC, Stegle O. **MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data.** *Genome Biology* (2020) 21:111. doi:10.1186/s13059-020-02015-1
- Argelaguet R, Velten B, Arnol D, Dietrich S, Zenz T, Marioni JC, Buettner F, Huber W, Stegle O. **Multi-Omics Factor Analysis — a framework for unsupervised integration of multi-omics data sets.** *Molecular Systems Biology* (2018) 14:e8124. doi:10.15252/msb.20178124
- Dietrich S, Oleś M, Lu J, et al. **Drug-perturbation-based stratification of blood cancer.** *Journal of Clinical Investigation* (2018) 128(1):427–445. doi:10.1172/JCI93801
- MOFA2 documentation: https://biofam.github.io/MOFA2/
- MOFA2 tutorials: https://biofam.github.io/MOFA2/tutorials.html
- `references/mofa-interpretation-guide.md` — variance interpretation, downstream analyses, CLL biology, pitfalls.
