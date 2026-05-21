---
id: "skill_21c4134d6e0745a08e4c9431dafaf6c8"
name: "bulk-omics-clustering"
display-name: "Unsupervised Clustering for Bulk Omics"
short-description: "Sample- or feature-level clustering on bulk transcriptomics, proteomics, and metabolomics matrices using hierarchical, k-means, HDBSCAN, and Gaussian mixture models, with optimal-k selection, stability testing, and cluster characterization. Use when you need to identify subgroups, gene modules, or batch/outlier structure in a quantitative matrix."
category: "multi_omics"
keywords: "clustering, hierarchical, k-means, HDBSCAN, GMM, silhouette, dendrogram, PCA, UMAP, gene modules, subtype discovery"
version: "1.0"
last-updated: "2026-05-20"
---

# Unsupervised Clustering for Bulk Omics

A systematic clustering toolkit covering the four algorithms that handle 95% of bulk-omics use cases (hierarchical, k-means, HDBSCAN, Gaussian mixture models), with cluster-number selection, stability testing, and cluster characterization. Python primary; R wrappers for ComplexHeatmap and dendextend visualizations.

## When to Use This Skill

✅ **Use this skill when you want to:**
- **Discover subtypes** in a patient cohort or cell-line panel from RNA-seq, proteomics, or metabolomics
- **Group genes by co-expression pattern** (a "module discovery" task on a transposed matrix)
- **Detect batch effects** or outlier samples that standard QC missed
- **Build a sanity-check visualization** (dendrogram, PCA-colored-by-cluster) before downstream stratified analysis

❌ **Don't use this skill for:**
- **Single-cell RNA-seq** — use Leiden/Louvain via Scanpy or Seurat. The clustering needs in single-cell are different (graph-based, scalable to 10⁵-10⁶ cells, neighborhood-aware).
- **Gene co-expression network analysis at scale** — WGCNA gives you a network + module eigengenes, which is richer than flat clustering. See the coexpression-network skill.
- **Differential expression** — clustering finds structure; DE tests group differences. They're complementary, not interchangeable.
- **Spatial or temporal trajectory inference** — clustering ignores order. Use trajectory tools (Slingshot, Monocle).

## Quick Start

```python
from scripts.load_example_data import load_example_clustering_data
from scripts.hierarchical_clustering import hierarchical_clustering
from scripts.plot_clustering_results import plot_pca_with_clusters
from scripts.export_results import export_all

ds = load_example_clustering_data()       # ALL-like synthetic, 128 samples
X  = ds["data"]                            # samples x features, z-scored
meta = ds["metadata"]                      # has true cell_type for validation

linkage_matrix, labels = hierarchical_clustering(X, n_clusters=2,
                                                 linkage_method="ward")
plot_pca_with_clusters(X, labels, output_path="qc/pca.png",
                       sample_names=ds["sample_names"])
export_all(X, labels, ds["sample_names"], ds["feature_names"],
           output_dir="clustering_out")
```

Expected runtime: under a minute on the bundled 128-sample × 1000-feature synthetic data. Hierarchical clustering with Ward linkage should cleanly separate the two simulated cell types.

## Installation

| Package | Version | License | Commercial | Install |
|---------|---------|---------|------------|---------|
| numpy | ≥ 1.22 | BSD-3 | ✅ | `pip install numpy` |
| pandas | ≥ 1.5 | BSD-3 | ✅ | `pip install pandas` |
| scikit-learn | ≥ 1.2 | BSD-3 | ✅ | `pip install scikit-learn` |
| scipy | ≥ 1.9 | BSD-3 | ✅ | `pip install scipy` |
| matplotlib | ≥ 3.6 | PSF-based | ✅ | `pip install matplotlib` |
| seaborn | ≥ 0.12 | BSD-3 | ✅ | `pip install seaborn` |
| hdbscan | ≥ 0.8.29 | BSD-3 | ✅ (optional) | `pip install hdbscan` |
| umap-learn | ≥ 0.5 | BSD-3 | ✅ (optional) | `pip install umap-learn` |
| statsmodels | ≥ 0.14 | BSD-3 | ✅ (optional) | `pip install statsmodels` |

**R (visualization wrappers):** `cluster`, `dendextend`, `pheatmap`, `ComplexHeatmap` (Bioconductor), `ggplot2`. All GPL/MIT, commercial use permitted.

```r
install.packages(c("cluster", "dendextend", "pheatmap", "ggplot2"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("ComplexHeatmap")
```

## Inputs

**Required:**

- **Data matrix** — numpy array, pandas DataFrame, or CSV/TSV/HDF5. Default orientation: rows = samples, columns = features. For *feature clustering* (gene modules), transpose first.
- **Comparable values** — z-scored, TPM/FPKM-normalized, VST-transformed, or otherwise on a single scale. Raw counts will give nonsense distances.

**Optional but recommended:**

- **Sample metadata** with known groupings (tissue, cohort, condition) — used to validate clustering with adjusted Rand index, and to color visualizations.
- **Background information**: known number of expected groups (e.g., "we have B-cell and T-cell ALL"), known outliers to drop, batch annotations.

**Hard requirements:**

- No NaN values in the matrix — impute or drop before clustering. The validator (`scripts/prepare_data.py`) checks this.
- At least 10 samples / features in the dimension being clustered. Below that, clustering metrics are unreliable.

## Outputs

| File | Contents |
|------|----------|
| `clustering_assignments.csv` | sample_id, cluster_label |
| `clustering_statistics.csv` | cluster, size, centroid (if applicable) |
| `clustering_validation_metrics.json` | silhouette, Davies-Bouldin, Calinski-Harabasz, plus ARI if true labels available |
| `clustering_stability.csv` | per-cluster bootstrap stability (if run) |
| `cluster_features_top.csv` | top distinguishing features per cluster (ANOVA / Kruskal-Wallis) |
| `cluster_analysis_object.pkl` | the fitted model (KMeans / GMM / HDBSCAN) or linkage matrix |
| `clustering_data_matrix.csv` | the prepared / normalized data fed into clustering |
| `figures/dendrogram.png` | (hierarchical only) full dendrogram with cut line |
| `figures/pca_clusters.png` | PC1 vs PC2 colored by cluster |
| `figures/umap_clusters.png` | (if UMAP requested) UMAP embedding |
| `figures/silhouette.png` | Per-sample silhouette plot |
| `figures/heatmap.png` | (R wrapper) ComplexHeatmap of top features × samples |
| `clustering_parameters.json` | All parameters, seeds, and software versions |

## Clarification Questions

**⚠️ CRITICAL: ASK THIS FIRST.**

1. **What is the matrix orientation, and what type of values are in it?** If clustering samples, rows must be samples. The values must already be on a single scale (TPM, VST, z-scores). Raw counts → reject and ask for normalization upstream.

2. **Are you clustering samples or features (genes/proteins)?** Sample clustering finds subtypes; feature clustering finds modules. The pipeline is identical except for one transpose, but the interpretation is different.

3. **Do you know how many clusters to expect, approximately?** "I have 4 treatment groups" → run k = 4 explicitly. "No idea" → run the k-selection sweep first. "I want outliers detected" → HDBSCAN.

4. **Are there known labels for validation?** If yes (e.g., cell type, tissue), we'll compute adjusted Rand index to check whether the clusters recover known biology — and decide if a mismatch means we found a *new* axis of variation or got it wrong.

5. **What's your sample size?** Below ~30, prefer hierarchical (deterministic, no random init). 30-5000, any method works. Above 5000, prefer k-means (HDBSCAN gets slow; hierarchical needs n² memory).

## Standard Workflow

```python
# 1. Prepare and validate
from scripts.prepare_data import load_and_prepare_data
X, samples, features = load_and_prepare_data(
    "your_matrix.csv", normalize_method="zscore"
)

# 2. Dimensionality reduction (optional, recommended for > 1000 features)
from scripts.dimensionality_reduction import apply_pca
X_pca, pca_model, var_explained = apply_pca(X, n_components=50)

# 3. Find a sensible k (skip if you already know)
from scripts.optimal_clusters import find_optimal_clusters
k_scan = find_optimal_clusters(X_pca, method="kmeans", k_range=range(2, 16))
best_k = k_scan["recommended_k"]

# 4. Cluster
from scripts.kmeans_clustering import kmeans_clustering
labels, model = kmeans_clustering(X_pca, n_clusters=best_k, n_init=50)

# 5. Validate
from scripts.cluster_validation import validate_clustering
metrics = validate_clustering(X_pca, labels)

# 6. Test stability (if results matter)
from scripts.stability_analysis import stability_analysis
stab = stability_analysis(X_pca, n_clusters=best_k, n_bootstrap=100)

# 7. Characterize
from scripts.characterize_clusters import top_features_per_cluster
top = top_features_per_cluster(X, labels, feature_names=features, top_n=25)

# 8. Visualize and export
from scripts.plot_clustering_results import plot_all_results
from scripts.export_results import export_all
plot_all_results(X, X_pca, labels, samples, features,
                 output_dir="clustering_out/figures")
export_all(X, labels, samples, features, validation=metrics,
           model=model, output_dir="clustering_out")
```

For R-only (recommended when ComplexHeatmap is needed):

```r
source("scripts/load_example_data.R")
ds <- load_example_clustering_data()

source("scripts/hierarchical_clustering.R")
res <- hierarchical_clustering(ds$data, n_clusters = 2)

source("scripts/plot_cluster_heatmap.R")
plot_cluster_heatmap(ds$data, res$cluster_labels,
                     output_dir = "clustering_out")
```

## When Scripts Fail

1. **Fix and retry** — most failures are missing packages (`hdbscan`, `umap-learn`) or NaN in the matrix.
2. **Modify** — algorithm parameters (`linkage_method`, `min_cluster_size`) usually need tuning; edit the call site.
3. **Use as reference** — read the function, adapt to a custom distance or weighting scheme, cite the source.
4. **Write from scratch** — rare; mostly for exotic non-Euclidean spaces.

## Decision Points

**Algorithm.**

| Choose | When |
|--------|------|
| Hierarchical (Ward) | n < 5000, deterministic results needed, dendrogram wanted, "I don't know k" |
| K-means | n > 1000, k known, compact spherical clusters expected |
| HDBSCAN | k unknown, outliers expected, density-based clusters |
| GMM | Soft probabilistic memberships needed, clusters may overlap |

**Distance metric.**

| Choose | When |
|--------|------|
| Euclidean | Normalized continuous data; default for k-means |
| Correlation (1 − Pearson) | Gene-expression *pattern* matters more than magnitude |
| Manhattan | Outlier-robust; works in high dimensions |
| Cosine | Sparse or directional data (rare in bulk omics) |

**Optimal k.** Multiple methods often disagree. Prioritize silhouette (most robust), then check biological plausibility, then test stability across nearby k values.

**Dimensionality reduction.** PCA before clustering whenever you have > 1000 features. Keep 80-95% variance. Use UMAP for visualization only — clustering on UMAP coordinates produces unreliable results because UMAP distorts distances.

## Common Issues

| Symptom | Cause | Fix |
|---------|-------|-----|
| `ValueError: Input contains NaN` | Missing values | Impute (KNN, median) or drop the offending rows/columns |
| `n_clusters exceeds n_samples` | Asked for more clusters than samples | Reduce k; ensure at least 10 samples |
| Ward linkage rejected with non-Euclidean distance | Ward requires Euclidean | Use Euclidean, or switch to average/complete linkage |
| HDBSCAN returns all `-1` (noise) | `min_cluster_size` too large for n | Reduce to 5-10 for n < 100 |
| Wildly imbalanced cluster sizes (one cluster has 99%) | Outliers dominating, wrong metric, or wrong k | Inspect the dominant cluster; try HDBSCAN to peel outliers first; try correlation distance |
| Different runs of k-means give different labels | Random init | Increase `n_init` to 50-100; or use hierarchical (deterministic) |
| Silhouette < 0.25 across all k | No real cluster structure exists | Don't cluster; the answer is "the data are continuous"; report PCA only |
| Clusters separate by batch, not biology | Batch effect dominates | Run ComBat / limma `removeBatchEffect()` before clustering |
| PCA on the matrix shows one giant blob | Either no structure or one outlier dominates | Identify and remove outliers; if blob persists, no structure exists |
| Memory error for `hierarchical_clustering` at n > 10⁴ | n² distance matrix is too large | Switch to k-means; use PCA to reduce features first |
| `umap-learn` import error | Optional dependency | `pip install umap-learn`; not required for clustering itself |
| Silhouette of 1.0 | Suspicious — usually means one cluster of size 1 | Inspect cluster sizes; almost certainly wrong |
| Identical cluster centroids | Initialization collapse | Use k-means++ init (default in scikit-learn), increase n_init |

## Best Practices

- **Always normalize first.** Z-score for Euclidean / Manhattan; correlation distance handles scaling internally.
- **Always PCA when > 1000 features.** Reduces noise, speeds clustering, and the first 20-50 PCs carry the relevant signal.
- **Test multiple k values, not just one.** Plot silhouette + Calinski-Harabasz across k = 2..15 before committing.
- **Use multiple validation metrics.** Single-metric optimization picks the metric's favorite cluster shape, not yours.
- **Set seeds.** `random_state = 42` everywhere. K-means with default seed will give a slightly different answer on every run.
- **Visualize before interpreting.** A 2D PCA colored by cluster + a per-sample silhouette plot reveal more than any number.
- **Test stability for important decisions.** Bootstrap resample, re-cluster, measure pairwise consistency. Below 0.7 = don't trust.
- **Characterize before reporting.** A cluster you can't explain (top features, enrichment) is not a finding.
- **Don't cluster on UMAP coordinates.** Cluster on PCA (or original space), then visualize on UMAP.

## Suggested Next Steps

1. **Differential expression between clusters** — use [bulk-rnaseq-counts-to-de-deseq2](../bulk-rnaseq-counts-to-de-deseq2/SKILL.md) to find genes that drive each cluster.
2. **Functional enrichment on cluster-defining genes** — [functional-enrichment-from-degs](../functional-enrichment-from-degs/SKILL.md) for pathway annotations.
3. **Survival or clinical-outcome stratification** by cluster — if your data is clinical, test whether clusters predict outcome.
4. **Refine** — if validation metrics are mediocre: try a different distance metric, drop outliers via HDBSCAN noise labels, or subset to highly variable features (top 1000-5000 by variance).

## Related Skills

- [bulk-rnaseq-counts-to-de-deseq2](../bulk-rnaseq-counts-to-de-deseq2/SKILL.md) — generates the VST matrix this skill clusters on.
- [bulk-rnaseq-differential-expression](../bulk-rnaseq-differential-expression/SKILL.md) — methodology for the downstream DE step.
- [functional-enrichment-from-degs](../functional-enrichment-from-degs/SKILL.md) — annotate cluster-defining gene lists.

## References

- `references/algorithm_selection.md` — algorithm-by-algorithm pros, cons, and parameter notes.
- `references/distance_metrics.md` — when to use which distance metric.
- `references/optimal_k.md` — methods for choosing k, with worked examples.
- `references/validation_metrics.md` — silhouette, Davies-Bouldin, Calinski-Harabasz interpretation.
- `references/best_practices.md` — workflow checklist and reporting standards.
- `references/decision-guide.md` — top-level decision tree for the whole workflow.
- `references/common_patterns.md` — five canonical patterns (subtype discovery, gene modules, etc.).
- `references/r_quick_start.md` — R-specific entry point.

**Primary citations:**

- Rousseeuw PJ (1987). *Silhouettes: a graphical aid to the interpretation and validation of cluster analysis.* J. Computational and Applied Mathematics 20: 53-65. DOI: 10.1016/0377-0427(87)90125-7
- Tibshirani R, Walther G, Hastie T (2001). *Estimating the number of clusters in a data set via the gap statistic.* J. R. Stat. Soc. B 63: 411-423.
- Campello RJGB, Moulavi D, Sander J (2013). *Density-based clustering based on hierarchical density estimates.* PAKDD. DOI: 10.1007/978-3-642-37456-2_14 (HDBSCAN)
- D'haeseleer P (2005). *How does gene expression clustering work?* Nature Biotechnology 23: 1499-1501. DOI: 10.1038/nbt1205-1499
- Hastie T, Tibshirani R, Friedman J (2009). *The Elements of Statistical Learning*, ch. 14. Springer.
