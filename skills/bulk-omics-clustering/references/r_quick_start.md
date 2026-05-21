# R Quick Start

The Python pipeline is the primary implementation. The R wrappers exist for two specific advantages:

1. **ComplexHeatmap** — produces the gold-standard heatmap visualizations used in genomics papers.
2. **dendextend** — flexible dendrogram styling that matplotlib can't match.

If you don't need either, stay in Python.

## Installation

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c(
  "cluster", "dendextend", "pheatmap", "ggplot2",
  "NbClust", "factoextra", "mclust", "dbscan"
))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("ComplexHeatmap", "ALL"))
```

| Package | Purpose | License |
|---------|---------|---------|
| cluster | k-means, PAM, agnes (hierarchical) | GPL-2 |
| dendextend | Dendrogram manipulation and styling | GPL-2 |
| pheatmap | Simple heatmap | GPL-2 |
| ComplexHeatmap | Annotated, multi-panel heatmaps | MIT |
| NbClust | 30 indices for optimal-k selection | GPL-2 |
| factoextra | Visualization for clustering results | GPL-2 |
| mclust | Gaussian mixture models | GPL-2 |
| dbscan | DBSCAN / HDBSCAN | GPL-2 |
| ALL | Example dataset (Acute Lymphoblastic Leukemia) | Artistic-2.0 |

## Load example data

The ALL dataset (Chiaretti et al. 2004) ships with 128 pediatric ALL samples split into B-cell (95) and T-cell (33) subtypes.

```r
source("scripts/load_example_data.R")
ds <- load_example_clustering_data()
str(ds)
# $ data        : num [1:128, 1:1000]
# $ sample_names: chr [1:128]
# $ feature_names: chr [1:1000]
# $ metadata    : data.frame with cell_type, bt_subtype
```

## Hierarchical clustering with dendrogram styling

```r
source("scripts/hierarchical_clustering.R")
res <- hierarchical_clustering(
  data           = ds$data,
  n_clusters     = 2,
  linkage_method = "ward.D2",
  distance_metric = "euclidean"
)

# res$clustering_object is the hclust object;
# pass to dendextend for further styling.
library(dendextend)
dend <- as.dendrogram(res$clustering_object)
dend <- color_branches(dend, k = 2)
plot(dend, main = "ALL dendrogram (B vs T cell)")
```

## Annotated heatmap with ComplexHeatmap

```r
source("scripts/plot_cluster_heatmap.R")
plot_cluster_heatmap(
  data           = ds$data,
  cluster_labels = res$cluster_labels,
  annotation     = ds$metadata[, "cell_type", drop = FALSE],
  output_dir     = "clustering_out",
  top_n_features = 50
)
```

The function picks the top 50 features by variance, clusters samples (columns) by the provided labels, and produces a heatmap with cluster colors and any annotation columns you pass.

## Optimal k with NbClust

`NbClust` aggregates 30 separate clustering indices and votes on the best k.

```r
library(NbClust)
nb <- NbClust(
  data    = ds$data,
  diss    = NULL,
  distance = "euclidean",
  min.nc  = 2, max.nc = 10,
  method  = "ward.D2",
  index   = "all"
)

cat("Best k by majority vote:", nb$Best.nc[1, ], "\n")
```

Slow on large data; works well for n ≤ 1000.

## When to switch to Python

R is great for visualization and the NbClust-style consensus. Python is better for:

- Anything involving scikit-learn pipelines.
- Large datasets (n > 5000).
- HDBSCAN — `hdbscan` Python package is more mature than R's `dbscan::hdbscan`.
- UMAP — `umap-learn` is the reference implementation.
- Reproducible workflows that integrate with downstream ML.

A reasonable hybrid: cluster in Python, export the labels + data matrix, visualize in R with ComplexHeatmap.

## Common R-specific issues

| Issue | Fix |
|-------|-----|
| `ALL` package not installed | `BiocManager::install("ALL")` |
| ComplexHeatmap silent on dendrogram clustering | Pass an `hclust` object explicitly: `Heatmap(mat, cluster_columns = as.dendrogram(hc))` |
| `NbClust` returns NaN for some indices | Some indices need n > some minimum; just ignore those |
| `factoextra::fviz_cluster` looks ugly | Use ggplot2 layering directly for finer control |
| Hierarchical clustering exhausts memory at n > 5000 | Switch to k-means in Python; R `hclust` is single-threaded and stores the full distance matrix |
