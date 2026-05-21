# Best Practices for Bulk-Omics Clustering

A workflow checklist drawn from the failure modes that show up most often when clustering bulk RNA-seq / proteomics / metabolomics data.

## Before you start

- [ ] **Know what question you are answering.** "Cluster the data" is not a question. "Are there latent disease subtypes in this cohort?" is. The question determines orientation (samples vs features), method, and how you validate.
- [ ] **Check whether clustering is the right tool.** If the structure is continuous (a gradient), clustering will impose artificial discrete boundaries. PCA + interpretation of the continuous axes is often better.
- [ ] **Profile the dataset.** n samples? n features? Missing values? Range of values? Batch annotations? Decisions about normalization, algorithm, and validation all depend on these.

## Data preparation

- [ ] **Normalize.** RNA-seq → use VST or TPM, never raw counts. Proteomics → log-transformed normalized intensities. Metabolomics → log + auto-scaling.
- [ ] **Handle missing values.** Drop features with > 50% missing. Drop samples with > 20% missing. Impute the rest (KNN for moderate missingness, median for sparse).
- [ ] **Filter low-variance features.** A feature with the same value across all samples contributes nothing. Drop features with variance below a small threshold.
- [ ] **Inspect outliers via PCA before clustering.** A single outlier sample will distort clusters everywhere else.
- [ ] **Check for batch effects.** PCA colored by batch should not show clear batch separation. If it does, either correct for batch (ComBat, limma `removeBatchEffect`) or include batch as a covariate in the downstream interpretation.
- [ ] **Center and scale (z-score) features** unless using a scale-invariant metric (correlation, cosine).

## Dimensionality reduction

- [ ] **PCA before clustering when features > 1000.** Keep enough components to explain 80-95% of variance. For typical bulk-omics datasets, 20-50 PCs is plenty.
- [ ] **Use UMAP for visualization only.** Distances in UMAP space are distorted; clustering on UMAP coordinates produces unstable results.
- [ ] **Document the number of PCs and the variance explained.** Reviewers will ask.

## Algorithm selection

- [ ] **Match algorithm to question.** See `references/algorithm_selection.md`. Hierarchical for exploration + dendrogram; k-means for large n with known k; HDBSCAN for unknown k with outliers; GMM for soft assignments.
- [ ] **Choose distance metric based on data type.** Euclidean for continuous normalized data; correlation for gene-expression *patterns*; Manhattan when outlier-robust.
- [ ] **Set random seed** (`random_state=42` everywhere). Otherwise k-means and GMM will give slightly different results on re-runs.
- [ ] **Use `n_init` ≥ 50 for k-means.** Default is 10, which is often too low for stable results.

## Choosing k

- [ ] **Compute multiple criteria** (silhouette, Calinski-Harabasz, elbow, Davies-Bouldin, possibly gap statistic).
- [ ] **Plot all criteria across a range of k** (k = 2 to 15 typically).
- [ ] **Shortlist 2-3 candidate k values** where criteria agree or peak.
- [ ] **Run stability analysis on candidates.** Stability matters more than internal metrics for downstream decisions.
- [ ] **Apply the biological lens.** A statistically optimal k that doesn't make biological sense is not the right answer.
- [ ] **Report what you tried.** Pre-register the criterion (e.g., "we picked k by maximizing silhouette") or document the rationale post-hoc honestly.

## Validation

- [ ] **Compute silhouette.** Required for any reported clustering.
- [ ] **Compute external metric (ARI) if labels exist.** Compares to ground truth.
- [ ] **Run bootstrap stability** for any clustering you'll publish.
- [ ] **Visualize PCA + cluster colors.** Should show clear separation.
- [ ] **Plot per-sample silhouette** to find borderline samples.
- [ ] **Check cluster sizes** — wildly imbalanced (one cluster has 95% of samples) signals a problem or genuinely strong dominant class.

## Characterization

- [ ] **Identify discriminating features per cluster** (ANOVA, Kruskal-Wallis, or simple mean-difference).
- [ ] **Inspect top features** — do they make biological sense?
- [ ] **Run pathway enrichment** on cluster-defining gene lists. See [functional-enrichment-from-degs](../../functional-enrichment-from-degs/SKILL.md).
- [ ] **Check correspondence with metadata** (cell type, tissue, treatment, batch). What variables correlate with cluster assignment?
- [ ] **Plot a heatmap of top features × samples**, with samples grouped by cluster.

## Reproducibility

- [ ] **Save the random seed** in `clustering_parameters.json`.
- [ ] **Save the parameter set** used by the algorithm.
- [ ] **Save the data matrix** that was clustered (the prepared, normalized version).
- [ ] **Save the model object** (linkage matrix, fitted KMeans, etc.).
- [ ] **Record software versions** (Python, scikit-learn, scipy, R packages).

## Reporting

For a publication-quality clustering result, include:

- Dataset description (n, features, source).
- Preprocessing pipeline (normalization, filtering, missing-value handling).
- Algorithm + parameters + random seed.
- How k was chosen (criteria used, candidate k values tested, final selection rationale).
- Validation metrics (silhouette mean/per-cluster, Davies-Bouldin or CH, ARI if applicable, stability).
- Visualization (PCA/UMAP with cluster colors; dendrogram if hierarchical; heatmap of top features).
- Characterization (top discriminating features per cluster; pathway enrichment summary).
- Software versions for reproducibility.

## Common mistakes

| Mistake | Why it's a problem |
|---------|--------------------|
| Clustering raw counts | Library-size differences dominate; not on a single scale |
| Skipping normalization with Euclidean distance | Feature scale dominates distance |
| Clustering on UMAP coordinates | UMAP distances are distorted |
| Reporting only one validation metric | Single-metric optimization picks for that metric's bias |
| Picking k by maximum silhouette without checking stability | High silhouette + low stability = overfit |
| Ignoring batch effects | Clusters by batch instead of biology |
| Clustering 100 features × 5 samples | Too few samples for any meaningful clustering |
| Trusting clustering with silhouette < 0.25 | No real structure exists |
| Not visualizing clusters | Miss obvious problems (batch effects, single dominant cluster, no separation) |
| Comparing clusterings across studies by hit count | Sample size and k-selection drive the difference |
| Using k-means on data with extreme outliers | Outliers distort centroids; HDBSCAN better |
| Using Ward linkage with correlation distance | Ward only works with Euclidean — script will warn and switch |
