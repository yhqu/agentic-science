---
id: "skill_ade4ef5b022242c3b9d2928427388f04"
name: "proteomics-diff-exp"
display-name: "Proteomics Differential Expression (limma + DEqMS)"
short-description: "Compute differential protein abundance from TMT or label-free MS data using limma linear models with DEqMS PSM-count-aware variance shrinkage. Use when you have protein- or PSM-level intensities, biological replicates per condition, and want statistically calibrated fold changes plus QC."
category: "proteomics"
keywords: "proteomics, mass spectrometry, TMT, LFQ, limma, DEqMS, differential expression, PSM, empirical Bayes"
version: "1.0"
last-updated: "2026-05-20"
---

# Proteomics Differential Expression (limma + DEqMS)

A reproducible pipeline for quantifying protein-level differential abundance from mass spectrometry data. It pairs a standard limma linear model with the DEqMS spectra-count-aware empirical Bayes step, so proteins quantified by many PSMs are weighted more heavily than those measured by a single spectrum.

## When to Use This Skill

Use this skill when you have:

- ✅ TMT or label-free quantification intensities at the protein or PSM level
- ✅ Spectral counts (PSMs, peptides) available — this is what powers DEqMS's variance model
- ✅ At least two biological replicates per condition (three or more strongly recommended)
- ✅ A need for moderated test statistics that account for measurement depth per protein

Skip this skill if:

- ❌ Your input is bulk RNA-seq counts — use `bulk-rnaseq-counts-to-de-deseq2` or `bulk-rnaseq-differential-expression`
- ❌ You have metabolomics intensities — normalization assumptions differ (peak picking, IS correction)
- ❌ You only have pre-computed fold changes without raw intensities — there is nothing to refit
- ❌ Your protein quantification has only one replicate per condition — limma needs within-group variance

## Quick Start

About two minutes end-to-end on the demo dataset (TMT 10-plex A431 cells, ExperimentHub `EH1663`):

```r
source("scripts/load_example_data.R")
data <- load_example_data()                  # downloads ~30s on first run
psm_data <- data$psm_data
metadata <- data$metadata

source("scripts/basic_workflow.R")           # PSM aggregation + limma + DEqMS
source("scripts/qc_plots.R")
generate_all_plots(fit_deqms, deqms_results, protein_matrix,
                   metadata, output_dir = "results", raw_matrix = raw_matrix)

source("scripts/export_results.R")
export_all(fit_deqms, deqms_results, protein_matrix, metadata,
           output_dir = "results")
```

Expected outcome: roughly 9,000 proteins quantified, a few hundred significant at `sca.adj.pval < 0.05` and `|log2FC| > 0.58` (1.5-fold).

## Installation

| Package | Version | License | Commercial use | Install command |
|---------|---------|---------|----------------|-----------------|
| limma | ≥3.50 | GPL (≥2) | yes | `BiocManager::install("limma")` |
| DEqMS | ≥1.12 | LGPL | yes | `BiocManager::install("DEqMS")` |
| ExperimentHub | ≥2.0 | Artistic-2.0 | yes | `BiocManager::install("ExperimentHub")` |
| matrixStats | ≥0.60 | Artistic-2.0 | yes | `install.packages("matrixStats")` |
| ggplot2 | ≥3.4 | MIT | yes | `install.packages("ggplot2")` |
| ggprism | ≥1.0.3 | GPL (≥3) | yes | `install.packages("ggprism")` |
| ggrepel | ≥0.9 | GPL-3 | yes | `install.packages("ggrepel")` |
| ComplexHeatmap | ≥2.10 | MIT | yes | `BiocManager::install("ComplexHeatmap")` |
| circlize | ≥0.4.15 | MIT | yes | `install.packages("circlize")` |
| rmarkdown | ≥2.20 | GPL-3 | yes | `install.packages("rmarkdown")` (optional, for PDF) |
| impute | ≥1.66 | GPL-2 | yes | `BiocManager::install("impute")` (optional, kNN imputation) |
| vsn | ≥3.66 | Artistic-2.0 | yes | `BiocManager::install("vsn")` (optional, VSN normalization) |
| svglite | ≥2.0 | GPL (≥2) | yes | `install.packages("svglite")` (optional; base R `svg()` is used as fallback) |

One-liner that covers the common path:

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("limma", "DEqMS", "ExperimentHub", "ComplexHeatmap"))
install.packages(c("ggplot2", "ggprism", "ggrepel", "circlize", "matrixStats"))
```

## Inputs

**Required.**

- A protein or PSM intensity table. Two accepted shapes:
  - PSM-level long table with a `gene` (or protein-ID) column and one numeric column per sample. This is preferred — the workflow runs `DEqMS::medianSweeping()` for you and counts PSMs per protein automatically.
  - Protein-level intensity matrix with proteins as rows and samples as columns (raw or log2). You will need to supply `psm_counts` separately for DEqMS to do meaningful variance correction.
- A `metadata` `data.frame` with row names equal to the sample column names and a `condition` factor.

**Optional but recommended.**

- A named numeric vector of PSM or peptide counts per protein (`psm_counts`). Without it the DEqMS step degenerates back to plain limma behaviour.
- Batch annotation if your design has multi-day or multi-plex effects — add the batch column to the design matrix before sourcing `basic_workflow.R`.

**Accepted source formats.** MaxQuant `proteinGroups.txt`, Proteome Discoverer protein exports, FragPipe `combined_protein.tsv`, or a generic CSV/TSV that matches the shapes above.

## Outputs

**CSV tables.**

- `all_results.csv` — full DEqMS table with `logFC`, `AveExpr`, `sca.t`, `sca.P.Value`, `sca.adj.pval`, `adj.P.Val` (limma), and per-protein `count`.
- `significant_results.csv` — filtered by `sca.adj.pval` and `|logFC|` thresholds.
- `normalized_protein_matrix.csv` — log2 protein intensities after imputation and normalization.
- `psm_counts.csv` — PSM tally per protein.
- `top100_proteins.csv` — top 100 ranked by DEqMS adjusted p-value.

**Analysis object.**

- `analysis_object.rds` — list containing `fit_deqms`, `deqms_results`, `protein_matrix`, `metadata`, `psm_counts`, `comparison_name`, and thresholds. Load with `obj <- readRDS("results/analysis_object.rds")` for downstream skills (`functional-enrichment-from-degs`, `lasso-biomarker-panel`, `coexpression-network`).

**Plots (PNG and SVG at 300 DPI).**

- `intensity_distribution` — paired boxplots before and after normalization.
- `missing_values_heatmap` — top 200 proteins with the most missingness.
- `pca_plot` — PCA of normalized intensities, coloured by condition.
- `sample_correlation_heatmap` — Pearson correlation with cell-level labels.
- `volcano_plot` — DEqMS `-log10(sca.adj.pval)` vs. logFC, top-10 labelled.
- `ma_plot` — log fold change vs. average expression.
- `variance_psm_plot` — log variance binned by PSM count (the DEqMS "trend" diagnostic).

**Reports.**

- `analysis_report.md` — always generated.
- `analysis_report.pdf` — generated if `rmarkdown` plus a LaTeX backend (e.g. `tinytex::install_tinytex()`) are present.

## Clarification Questions

⚠️ **CRITICAL: ASK THIS FIRST.**

1. **Input source.** Do you want to run the bundled TMT 10-plex demo (A431 cells, ~30 s download) or analyse your own data? If your own, is it MaxQuant `proteinGroups.txt`, Proteome Discoverer output, FragPipe `combined_protein.tsv`, or a generic CSV? And — critically — do you have PSM or peptide counts available?

2. **Contrast.** Which two (or more) conditions should we compare? For the demo, the default is `miR372-ctrl`; alternatives are `miR191-ctrl` and `miR519-ctrl`.

3. **Imputation strategy.** MinProb (default; assumes Missing Not At Random, draws from the low-intensity tail) or kNN (assumes Missing At Random)? See `references/normalization-guide.md`.

4. **Significance thresholds.** Standard (`sca.adj.pval < 0.05`, `|log2FC| > 0.58`), relaxed, or stringent (`sca.adj.pval < 0.01`, `|log2FC| > 1`)?

5. **Batch or covariates?** Any plex, batch, or technical covariate that should enter the design matrix? Pass them in `metadata` before sourcing the workflow.

## Standard Workflow

The pipeline is implemented as four sourceable scripts. Run them in order. Each prints a verification line on success — if you don't see it, re-run rather than improvising inline code.

**Step 1 — load data.**

```r
source("scripts/load_example_data.R")
data <- load_example_data()
psm_data <- data$psm_data
metadata <- data$metadata
```

For your own data, populate `psm_data` (or `protein_matrix` + `psm_counts`) and `metadata`, then call `validate_input_data()`.

**Step 2 — DE analysis.**

```r
source("scripts/basic_workflow.R")
```

Reads `psm_data` (or `protein_matrix`), aggregates with `medianSweeping`, filters proteins with >50% missingness in every condition, imputes, normalizes, fits `lmFit` + `contrasts.fit` + `eBayes`, then runs `spectraCounteBayes` for the PSM-aware variance step. Creates `fit_deqms`, `deqms_results`, `protein_matrix`, `raw_matrix`, and `psm_counts` in the global environment.

**Step 3 — plots.**

```r
source("scripts/qc_plots.R")
generate_all_plots(fit_deqms, deqms_results, protein_matrix,
                   metadata, output_dir = "results", raw_matrix = raw_matrix)
```

**Step 4 — exports.**

```r
source("scripts/export_results.R")
export_all(fit_deqms, deqms_results, protein_matrix, metadata,
           output_dir = "results")
```

Verification messages, in order:

- `✓ Example data loaded successfully`
- `✓ Proteomics DE analysis completed successfully!`
- `✓ All plots generated successfully!`
- `=== Export Complete ===`

## Customizing the Analysis

Set the relevant variable before sourcing `basic_workflow.R`:

```r
comparison_name      <- "miR519-ctrl"
imputation_method    <- "kNN"        # "MinProb" (default) or "kNN"
normalization_method <- "quantile"   # "median" (default), "quantile", or "none"
padj_threshold       <- 0.01
lfc_threshold        <- 1
source("scripts/basic_workflow.R")
```

For paired designs or batch covariates, edit the design line in `basic_workflow.R` (`model.matrix(~0 + condition + batch, ...)`) rather than building one inline.

## When Scripts Fail

1. **Fix and retry** — most failures are missing packages. Install with `BiocManager::install()` or `install.packages()` and re-source.
2. **Modify the script** — edit `basic_workflow.R` for design changes, `qc_plots.R` for plot tweaks. Note the change in a comment.
3. **Read as a reference** — if you need a one-off variant, copy the relevant section and adapt.
4. **Write from scratch** — last resort. Document why the pipeline could not be used.

## Decision Points

- **PSM aggregation.** Always start from PSM-level data when you can. Going protein-level loses the spectra-count variance signal that DEqMS exploits.
- **Imputation threshold.** Drop proteins with >50% missingness in every condition (default). For exploratory work where condition-specific proteins matter, lower the threshold.
- **Normalization.** Median centering is safe and additive on log2 intensities. Use quantile normalization if you see large between-sample distribution drift in `intensity_distribution.png`. VSN if variance scales with intensity (LFQ).
- **`sca.adj.pval` vs. `adj.P.Val`.** Always cite the DEqMS-adjusted value. The plain limma column is exposed only so you can demonstrate how much the PSM-count moderation changed things.

## Common Issues

| Symptom | Likely cause | Resolution |
|---------|--------------|------------|
| `ExperimentHub` timeout fetching `EH1663` | Network or Bioconductor mirror | `options(timeout = 600)` and re-run; or `ExperimentHub::setExperimentHubOption("CACHE", ...)` to a writable directory |
| `cannot open file 'scripts/...'` | Working directory is wrong | `setwd()` to the skill root before sourcing |
| `medianSweeping` errors with "group_col not found" | PSM table has no `gene` column | Rename your protein-ID column to `gene` or pass the correct column index manually |
| All proteins filtered after missingness step | Threshold too strict for sparse LFQ data | Lower the per-condition non-missing fraction (default 0.5) in `basic_workflow.R` |
| Zero significant proteins | Real null effect, or wrong contrast | Look at the PCA — if conditions don't separate, the contrast is the issue, not the test |
| Warning: `count contains NAs` after DEqMS step | Some proteins missing from `psm_counts` | Script replaces NA counts with 1; consider whether those proteins should be excluded |
| `SVG export failed` | `svglite` not installed or system libs missing | Ignore — `qc_plots.R` falls back to base `svg()`. PNG always succeeds |
| `tinytex` not installed | Can't build PDF report | `tinytex::install_tinytex()` (one-time, ~250 MB); markdown report is fine on its own |
| PCA shows samples grouped by batch, not condition | Uncorrected batch effect | Add `batch` to the design matrix in `basic_workflow.R`, or pre-correct with `sva::ComBat` |
| `spectraCounteBayes` warning about negative variance | Pathological PSM count distribution (lots of single-PSM proteins) | Inspect the `variance_psm_plot.png` — consider filtering proteins with `count == 1` |
| Volcano plot empty above threshold line | Too stringent thresholds for the dataset | Lower `padj_threshold` or `lfc_threshold` and re-export |

## Best Practices

- Always inspect `variance_psm_plot.png` to confirm the DEqMS variance trend is monotonically decreasing with PSM count. If it isn't, your spectral counts are probably wrong.
- Quote the DEqMS adjusted p-value (`sca.adj.pval`) in tables and reports, not the plain `adj.P.Val`.
- Persist `analysis_object.rds` and load it from downstream skills rather than re-running the pipeline.
- Validate hits with an orthogonal assay (western, parallel reaction monitoring) before claims of biological discovery.

## Suggested Next Steps

1. **Functional enrichment** of the significant gene list → `functional-enrichment-from-degs`.
2. **Biomarker panel construction** from the DE proteins as features → `lasso-biomarker-panel`.
3. **Co-expression module detection** from the normalized matrix → `coexpression-network`.
4. **Survival association** of single proteins or signatures → `survival-analysis-clinical`.

## Related Skills

| Skill | Relationship | When to use |
|-------|--------------|-------------|
| `bulk-rnaseq-counts-to-de-deseq2` | Alternative | RNA-seq counts instead of MS intensities |
| `lasso-biomarker-panel` | Downstream | Build a minimal predictive panel from DE proteins |
| `coexpression-network` | Downstream | Identify protein modules from the normalized matrix |
| `survival-analysis-clinical` | Downstream | Test protein abundance against time-to-event outcomes |

## References

- Zhu Y, Orre LM, Tran YZ, Mermelekas G, Johansson HJ, Malyutina A, Anders S, Lehtiö J. *DEqMS: a method for accurate variance estimation in differential protein expression analysis*. Molecular & Cellular Proteomics. 2020;19(6):1047–1057.
- Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. *limma powers differential expression analyses for RNA-sequencing and microarray studies*. Nucleic Acids Research. 2015;43(7):e47.
- Tyanova S, Temu T, Cox J. *The MaxQuant computational platform for mass spectrometry-based shotgun proteomics*. Nature Protocols. 2016;11:2301–2319.
- Local references:
  - [`references/proteomics-reference.md`](references/proteomics-reference.md) — pipeline anatomy, design matrices, TMT vs. LFQ trade-offs.
  - [`references/normalization-guide.md`](references/normalization-guide.md) — decision tree for normalization and imputation choices.
