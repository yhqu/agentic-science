---
id: "skill_2484cfbd7397411994abc0b09649f3fb"
name: "coexpression-network"
display-name: "Gene Co-expression Networks (WGCNA)"
short-description: "Build weighted gene co-expression networks from normalized RNA-seq, identify modules of coordinately expressed genes, correlate modules with sample traits, and surface hub genes. Use when you have at least 15 samples (ideally 20+), normalized expression data (VST/rlog/TPM — not raw counts), and want to find gene modules associated with phenotypes."
category: "transcriptomics"
keywords: "wgcna, co-expression, gene module, hub gene, scale-free network, eigengene, module-trait correlation, blockwiseModules"
version: "1.0"
last-updated: "2026-05-20"
---

# Gene Co-expression Networks (WGCNA)

WGCNA (Weighted Gene Co-expression Network Analysis; Langfelder & Horvath 2008) clusters genes by similarity of expression across samples into **modules**, summarizes each module by an **eigengene**, and correlates eigengenes with traits to find the parts of the transcriptome that respond to a phenotype. Inside each module, intramodular connectivity ranks genes from peripheral to **hub** — candidate regulators worth wet-lab follow-up.

This skill encapsulates a tested R workflow (soft-power selection → network construction → module-trait correlation → hub-gene ranking → enrichment) with both PNG and SVG output and a focused troubleshooting reference.

## When to Use This Skill

Use when:
- You have **≥15 samples** (20+ recommended) of bulk RNA-seq, microarray, or proteomics
- Data is **normalized** (VST or rlog from DESeq2, TPM, log2-CPM) — **not raw counts**
- You want **gene modules** rather than individual gene calls
- You want **hub genes** in those modules as candidate regulators
- You want to **correlate modules with phenotypic traits** (treatment, dose, time, clinical scores)
- Batch effects are absent or already corrected

Do not use when:
- Sample size is <15 — correlations are too unstable; use differential-correlation methods instead
- The data is single-cell — WGCNA assumes bulk; for scRNA-seq use hdWGCNA or signature analysis
- The data has strong uncorrected batch effects — fix those first (ComBat, limma::removeBatchEffect)
- The goal is differential expression — use DESeq2/edgeR/limma, not WGCNA

## Quick Start

```r
library(WGCNA); allowWGCNAThreads()

source("scripts/load_example_data.R")
data <- load_example_wgcna_data()   # Female mouse liver, ~135 samples
datExpr <- data$datExpr             # samples × genes (note the orientation)
meta    <- data$meta

source("scripts/wgcna_workflow.R")
results <- run_wgcna_analysis(
  datExpr,
  meta,
  traits   = c("weight_g", "Glucose_mg_dl"),
  organism = "mouse"
)

source("scripts/plot_all_wgcna.R")
plot_all_wgcna(results, output_dir = "wgcna_results/")

source("scripts/export_wgcna_results.R")
export_all(results, output_dir = "wgcna_results/")
```

Runtime: ~3–8 minutes for 5,000 genes × 100 samples on a laptop; scales with `genes^2`.

## Installation

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("WGCNA", "ComplexHeatmap", "clusterProfiler", "org.Hs.eg.db"))
install.packages(c("ggplot2", "circlize"))
```

For mouse / rat enrichment swap `org.Hs.eg.db` for `org.Mm.eg.db` or `org.Rn.eg.db`.

| Package | Version | License | Commercial use | Install |
|---|---|---|---|---|
| WGCNA | >=1.70 | GPL-2+ | yes (comply with GPL) | `BiocManager::install("WGCNA")` |
| ggplot2 | >=3.3 | MIT | yes | `install.packages("ggplot2")` |
| ComplexHeatmap | >=2.10 | MIT | yes | `BiocManager::install("ComplexHeatmap")` |
| circlize | >=0.4 | GPL-2+ | yes (comply with GPL) | `install.packages("circlize")` |
| clusterProfiler | >=4.0 | Artistic-2.0 | yes | `BiocManager::install("clusterProfiler")` |
| org.\<X\>.eg.db | >=3.14 | Artistic-2.0 | yes | `BiocManager::install("org.Hs.eg.db")` |
| svglite | >=2.0 | GPL-2+ | yes | optional; PNG fallback if missing |

## Inputs

Required:
- **Normalized expression matrix** (CSV/TSV) — rows = genes, columns = samples. Values must be VST, rlog, TPM, FPKM, or log2(counts+pseudocount). The workflow transposes internally to the samples × genes matrix WGCNA expects.
- **Sample metadata** (CSV/TSV) — row index matches sample columns of the expression matrix; columns are traits (numeric for continuous; binary 0/1 for categorical; multi-level factors should be one-hot encoded upstream).

Optional:
- **DE result table** — for highlighting differentially expressed genes on the network plots
- **Custom gene list** — when restricting the analysis to a curated set rather than the most-variable top-N

Data requirements:
- No NA values (impute or drop genes with too many missing)
- Samples must match between expression and metadata
- 5,000–15,000 top-variable genes is the typical analysis window

## Outputs

Tables:
- **`wgcna_gene_modules.csv`** — gene-level: symbol, module color, intramodular connectivity (`kWithin`), module membership (`MM`), hub score (`MM × kWithin`)
- **`wgcna_hub_genes.csv`** — top hub genes per module ranked by `hub_score`
- **`wgcna_module_trait_cor.csv`** — Spearman/Pearson correlations between module eigengenes and traits, with p-values
- **`wgcna_eigengenes.csv`** — module eigengene values per sample
- **`wgcna_report.md`** — human-readable summary of modules, top hubs, and significant trait associations

Plots (PNG + SVG, fallback to PNG only if svglite is unavailable):
- **`soft_power_selection.{png,svg}`** — scale-free fit and mean connectivity vs power
- **`module_dendrogram.{png,svg}`** — gene dendrogram with module-color band
- **`module_trait_correlation.{png,svg}`** — module × trait heatmap with correlations and p-values
- **`eigengene_heatmap.{png,svg}`** — module eigengenes × samples, with metadata annotations
- **`hub_genes_barplot.{png,svg}`** — top hub genes per module

Persistent R objects:
- **`wgcna_network.rds`** — full `blockwiseModules` output (TOM not saved by default — set `saveTOMs=TRUE` if you need it)
- **`wgcna_module_colors.rds`** — gene → color mapping
- **`wgcna_expression_matrix.rds`** — the filtered samples × genes matrix used
- **`wgcna_full_results.rds`** — the complete list returned by `run_wgcna_analysis()`

Downstream consumers: **functional-enrichment-from-degs** (per-module GO/KEGG), **bulk-omics-clustering** (sample clustering by eigengene), **upstream-regulator-analysis** (TF inference within a module).

## Clarification Questions

⚠️ **CRITICAL: ASK THIS FIRST**

1. **Do you have normalized expression data and sample metadata ready, or want to start with the example mouse liver dataset (~135 samples)?** Example-data path skips questions 2–5.
2. **How is the expression matrix normalized?** VST or rlog from DESeq2 (preferred for RNA-seq), TPM/FPKM (already normalized), microarray (already normalized). Raw counts must be normalized first.
3. **How many samples are there?** <15: WGCNA is not the right tool. 15–30: use conservative parameters. 30–50: standard. 50+: comfortable for finer-grained modules.
4. **Which traits should be correlated with modules?** Provide column names from the metadata. Continuous variables stay numeric; binary become 0/1; multi-level factors should be one-hot encoded beforehand.
5. **Gene-filtering strategy?** Top N most variable (default, N=5,000 for medium samples, 10,000+ for large), expression-threshold + variance, or a pre-filtered list (e.g. DE genes only)?
6. **Organism for enrichment?** human, mouse, rat, or skip enrichment. Affects which OrgDb is loaded.

## Standard Workflow

1. **Load and orient** the expression matrix. WGCNA wants samples × genes; the loader transposes from the typical genes × samples format. `goodSamplesGenes()` flags problematic rows and columns.
2. **Select variable genes** — top-N by coefficient of variation (default 5,000). Lowly-variable genes add noise without information.
3. **Inspect sample dendrogram** for outliers; remove or document.
4. **Pick soft-thresholding power** with `pickSoftThreshold()` — the smallest power that reaches R² ≥ 0.85 for scale-free topology fit. Typical: 6–12 for RNA-seq.
5. **Build the network** with `blockwiseModules()` — TOM construction, hierarchical clustering, module identification. `TOMType="signed"`, `minModuleSize=30`, `mergeCutHeight=0.25` are defaults.
6. **Compute eigengenes** per module and **correlate with traits** (Pearson by default). Adjust p-values for multiple modules.
7. **Identify hub genes** per module via intramodular connectivity and module membership.
8. **Enrich** modules with `clusterProfiler::enrichGO`/`enrichKEGG` for biological interpretation (optional).
9. **Visualize**: power-selection diagnostic, module dendrogram, module-trait heatmap, eigengene heatmap with sample annotations, top-hub bar plots.
10. **Export** the gene-module table, hub list, eigengenes, and the full R object for downstream skills.

## When Scripts Fail

1. **Fix and retry (90%)** — typically missing R packages (`BiocManager::install("WGCNA")`) or trait column naming.
2. **Edit the script (5%)** — uncommon parameter overrides (e.g. signed-hybrid network, `corType="bicor"`) belong in `build_network.R`.
3. **Reference and adapt (4%)** — `references/wgcna_complete_reference.md` walks every step in plain R; copy + modify when subprocess constraints make sourcing the helpers awkward.
4. **From scratch (1%)** — only if WGCNA itself is unavailable in your environment.

## Decision Points

Soft-power selection:
- Default: smallest power where scale-free R² ≥ 0.85
- If no power reaches 0.85, use the highest R² achieved and document the limitation
- If recommended power > 20, the data is unlikely to be suitable for WGCNA — investigate batch / normalization before forcing it

`minModuleSize`:
- 20–30 for focused gene sets or small networks
- 30 default
- 50–100 for large networks (>10,000 genes) where you want broad biological themes

`mergeCutHeight`:
- 0.15 — aggressive merging (modules with eigengene correlation > 0.85 collapse)
- 0.25 default (correlation > 0.75 merge)
- 0.35 — conservative merging; keep similar modules separate

Network type:
- `"signed"` default — positive correlations only; matches biological networks; recommended
- `"unsigned"` — both signs treated equally; legacy microarray analyses
- `"signed hybrid"` — middle ground; rare

Correlation method:
- `"pearson"` default — fast, standard
- `"bicor"` — biweight midcorrelation, robust to outliers; slower; use with heterogeneous samples

When trait-module correlation has |r| > 0.7 and adjusted p < 0.05, the association is strong; |r| > 0.5 with p < 0.05 is meaningful; |r| < 0.3 is weak regardless of p-value at large n.

## Common Issues

| Symptom | Cause | Resolution |
|---|---|---|
| Scale-free R² never reaches 0.85 | Batch effects, mixed cell types, poor normalization | Inspect PCA for batch structure; correct with ComBat or limma::removeBatchEffect; retry |
| All genes assigned to grey module | `minModuleSize` too large or too few variable genes | Lower `minModuleSize` to 20–25; increase top-N to 10k+ |
| One giant module dominates | `mergeCutHeight` too low — modules being over-merged | Raise to 0.30–0.35; or raise `deepSplit` to 3 |
| Recommended power > 20 | Data not scale-free | Re-filter genes, re-check normalization, consider whether WGCNA is appropriate |
| Memory error during network construction | Too many genes for available RAM | Reduce to 5–8k genes, or use `maxBlockSize=5000` for blockwise execution |
| No module-trait correlations significant | Traits not numerically encoded, weak biology, or too few samples | Ensure traits are numeric; check sample size; try alternative traits |
| Sample-name mismatch | Different sample IDs in expression vs metadata | Intersect: `common <- intersect(rownames(datExpr), rownames(meta))`; subset both |
| SVG export fails silently | svglite missing | PNG is always saved — install svglite if you need SVG: `install.packages("svglite")` |
| Module colors differ between runs | Colors are assigned alphabetically by module size; small differences flip them | Track modules by gene composition / eigengene, not color |
| Enrichment returns no terms | Wrong organism OrgDb, gene-ID format mismatch | Verify organism; convert ENSEMBL→SYMBOL with `bitr` before enrichment |
| `goodSamplesGenes()` removes many genes | Genes with too many zeros or constant values | Investigate the expression matrix; this is informative, not noise |
| Slow first run | Default single-threaded mode | `enableWGCNAThreads(nThreads=4)` (POSIX); avoid in RStudio session — use `allowWGCNAThreads()` |

See `references/troubleshooting.md` for detailed diagnostics.

## Best Practices

- **Normalize before WGCNA.** Use VST for n ≥ 30, rlog for n < 30, or TPM/FPKM if that's all you have. Raw counts violate WGCNA assumptions.
- **Correct batch effects first.** They create spurious co-expression modules. Use ComBat or `limma::removeBatchEffect()`.
- **Filter genes by variance**, not by significance. WGCNA is unsupervised — selecting on a trait creates circularity.
- **Document your parameters.** `top_n_genes`, `power`, `minModuleSize`, `mergeCutHeight`, `networkType`, `corType` — save them in a YAML or RDS next to the output.
- **Ignore the grey module** for biological interpretation — it is "everything that didn't cluster."
- **Validate hub genes** with at least one orthogonal signal: GO enrichment, presence in a curated TF list, overlap with DE results, or experimental knockdown.
- **State the rule for picking power.** "Smallest power with R² ≥ 0.85" is the standard; depart from it only with explicit justification.

## Suggested Next Steps

- **functional-enrichment-from-degs** — feed per-module gene lists into GO / KEGG / Reactome to assign each module a biological function. Direct consumer of `wgcna_gene_modules.csv`.
- **upstream-regulator-analysis** — for hub genes in a trait-associated module, identify upstream TFs whose binding signatures could explain the co-expression. Useful for hypothesis generation.
- **bulk-omics-clustering** — cluster samples on the module-eigengene matrix to find phenotypic subgroups; complementary to the trait-correlation analysis here.
- **grn-pyscenic** — if a module contains TFs and you want to learn directional regulatory edges, run SCENIC on a single-cell counterpart of your bulk dataset.

## Related Skills

- **bulk-rnaseq-counts-to-de-deseq2** — produces the normalized matrix and DE list this skill consumes
- **functional-enrichment-from-degs** — interprets module gene lists
- **upstream-regulator-analysis** — extends module discovery to TF inference
- **grn-pyscenic** — single-cell directional analog

## References

Files under `references/`:
- `best_practices.md` — sample size, gene filtering, batch effects, common pitfalls
- `parameter_tuning.md` — `top_n_genes`, `power`, `minModuleSize`, `deepSplit`, `mergeCutHeight` with worked scenarios
- `wgcna_complete_reference.md` — every step of the workflow expressed as standalone R, for when sourcing the helpers is inconvenient
- `troubleshooting.md` — diagnostics for installation, network construction, module detection, enrichment, and visualization failures

Primary citations:
- Langfelder P, Horvath S (2008) WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics* 9:559.
- Zhang B, Horvath S (2005) A general framework for weighted gene co-expression network analysis. *Stat Appl Genet Mol Biol* 4(1):Article17.
- Langfelder P, Horvath S (2012) Fast R Functions for Robust Correlations and Hierarchical Clustering. *J Stat Softw* 46(11).
- Langfelder P, et al. (2011) Is My Network Module Preserved and Reproducible? *PLoS Comput Biol* 7(1):e1001057.

External resources:
- WGCNA documentation: https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/
- WGCNA tutorials: https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/Tutorials/
- Bioconductor package: https://bioconductor.org/packages/WGCNA/
