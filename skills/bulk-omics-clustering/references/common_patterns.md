# Common Clustering Patterns

Five canonical workflows. Pick the one that matches your question, adapt the parameters.

## Pattern 1: Sample subtype discovery

**Question:** Are there latent subtypes in this patient cohort or cell-line panel that I haven't seen?

```python
from scripts.prepare_data        import load_and_prepare_data
from scripts.dimensionality_reduction import apply_pca
from scripts.optimal_clusters    import find_optimal_clusters
from scripts.hierarchical_clustering import hierarchical_clustering
from scripts.cluster_validation  import validate_clustering
from scripts.stability_analysis  import stability_analysis
from scripts.characterize_clusters import top_features_per_cluster
from scripts.plot_clustering_results import plot_all_results
from scripts.export_results      import export_all

X, samples, features = load_and_prepare_data("data.csv", normalize_method="zscore")
X_pca, _, _ = apply_pca(X, n_components=30)

# Scan k = 2..10
scan = find_optimal_clusters(X_pca, method="hierarchical", k_range=range(2, 11))
best_k = scan["recommended_k"]

linkage_mat, labels = hierarchical_clustering(X_pca, n_clusters=best_k,
                                              linkage_method="ward")

metrics = validate_clustering(X_pca, labels)
stab    = stability_analysis(X_pca, n_clusters=best_k, method="hierarchical",
                             n_bootstrap=100)
top     = top_features_per_cluster(X, labels, feature_names=features, top_n=25)

plot_all_results(X, X_pca, labels, samples, features,
                 output_dir="subtype_out/figures")
export_all(X, labels, samples, features,
           validation=metrics, model=linkage_mat,
           output_dir="subtype_out")
```

What to look for in the output:
- Silhouette > 0.4 and stability > 0.7 — clusters are meaningful.
- Top features per cluster are biologically interpretable (e.g., immune markers in one cluster, proliferation markers in another).
- PCA colored by cluster shows clean separation.

## Pattern 2: Gene module discovery

**Question:** Which genes are co-expressed across my conditions?

```python
import numpy as np
from scripts.prepare_data        import load_and_prepare_data
from scripts.hierarchical_clustering import hierarchical_clustering
from scripts.export_results      import export_all

# Note: transpose so rows are genes, columns are samples
X, samples, genes = load_and_prepare_data("expression.csv", normalize_method=None)
X_gene = X.T

# Keep top-variance genes (modules require variation)
gene_vars = X_gene.var(axis=1)
keep = np.argsort(gene_vars)[-2000:]
X_gene = X_gene[keep]
gene_subset = [genes[i] for i in keep]

# Correlation distance is the right metric for gene patterns
linkage_mat, modules = hierarchical_clustering(
    X_gene, n_clusters=20,
    linkage_method="average",
    distance_metric="correlation"
)

export_all(X_gene, modules, gene_subset, samples,
           output_dir="modules_out")
```

WGCNA is a more sophisticated tool for this exact problem if you need module eigengenes and module-trait correlations.

## Pattern 3: Method comparison for robustness

**Question:** Does my finding survive when I try different clustering methods?

```python
from sklearn.metrics import adjusted_rand_score

from scripts.hierarchical_clustering import hierarchical_clustering
from scripts.kmeans_clustering   import kmeans_clustering
from scripts.density_clustering  import hdbscan_clustering
from scripts.model_based_clustering import gmm_clustering

results = {}
results["hierarchical"] = hierarchical_clustering(X, n_clusters=k)[1]
results["kmeans"]       = kmeans_clustering     (X, n_clusters=k, n_init=50)[0]
results["gmm"]          = gmm_clustering        (X, n_clusters=k)[0]
results["hdbscan"]      = hdbscan_clustering    (X, min_cluster_size=20)[0]

# Pairwise agreement (skipping HDBSCAN if it found a different k)
for a in results:
    for b in results:
        if a < b:
            ari = adjusted_rand_score(results[a], results[b])
            print(f"{a:>14} vs {b:<14}: ARI = {ari:.3f}")
```

ARI > 0.7 across pairs → the clustering is robust. < 0.5 → the methods see different things; investigate before drawing conclusions.

## Pattern 4: Outlier detection + clean clustering

**Question:** Which samples are weird, and what clusters do the normal samples form?

```python
from scripts.density_clustering   import hdbscan_clustering
from scripts.kmeans_clustering    import kmeans_clustering

# Step 1: HDBSCAN to identify noise samples
noise_labels, _ = hdbscan_clustering(X, min_cluster_size=10)
noise_mask = noise_labels == -1
print(f"Outliers flagged: {noise_mask.sum()} of {len(X)}")

# Step 2: cluster the clean subset with k-means
X_clean = X[~noise_mask]
samples_clean = [s for s, m in zip(samples, noise_mask) if not m]
labels_clean, _ = kmeans_clustering(X_clean, n_clusters=5, n_init=50)
```

Inspect outliers manually before discarding — they may be valuable rare phenotypes, not technical errors.

## Pattern 5: Time-series / trajectory-like

**Question:** Do my samples align with a known temporal or developmental order?

```python
from scripts.hierarchical_clustering import hierarchical_clustering

# Correlation distance picks up shared expression trajectories
linkage_mat, labels = hierarchical_clustering(
    X, n_clusters=5,
    linkage_method="average",
    distance_metric="correlation"
)

# Compare to known time labels
from sklearn.metrics import adjusted_rand_score
ari = adjusted_rand_score(known_time_bin, labels)
print(f"ARI vs known timepoints: {ari:.3f}")
```

If the question is genuinely temporal (pseudotime, branching), use a trajectory-inference tool instead — clustering ignores order by design.

## Quality bar across all patterns

For any clustering you'll publish or use as the basis for a downstream decision:

- Silhouette score reported.
- Stability ≥ 0.7 confirmed via bootstrap.
- PCA / UMAP visualization with cluster colors.
- Top-feature characterization per cluster.
- Method, parameters, random seed, software versions documented.

If you can't tick all five, the clustering is exploratory and should be labeled as such.
