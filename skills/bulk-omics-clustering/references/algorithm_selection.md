# Algorithm Selection

Four algorithms cover almost every bulk-omics clustering need. Each makes different assumptions; the right choice depends on sample size, expected cluster shape, and whether you know k.

## Quick comparison

| Algorithm | n range | Requires k | Cluster shape | Handles outliers | Deterministic |
|-----------|---------|-----------|---------------|------------------|---------------|
| Hierarchical | 10-5000 | No (cut tree at any k) | Any | No | Yes |
| K-means | 100-10⁶ | Yes | Spherical | No (forces into clusters) | No (seed-dependent) |
| HDBSCAN | 100-50,000 | No (automatic) | Arbitrary | Yes (`-1` noise label) | Yes |
| GMM | 100-10,000 | Yes | Elliptical (covariance-aware) | Partial (low-prob membership) | No |

## Hierarchical clustering

Agglomerative bottom-up: start with each sample as its own cluster, merge the closest pair iteratively, build a tree.

**Strengths:**
- A dendrogram reveals relationships at every scale — you can cut at k = 2, then k = 5, and see how the smaller groups nest inside the larger ones.
- Deterministic. Same input → same output, every time. Great for reproducibility.
- No need to commit to k upfront.

**Weaknesses:**
- O(n²) memory (distance matrix). Becomes painful above n ≈ 5000.
- Sensitive to outliers, especially with single linkage.
- The merge decisions are greedy and locally optimal — cannot be reversed once made.

**Linkage methods.** All take the same dataset and produce different trees:

| Linkage | Distance between clusters | Use when |
|---------|---------------------------|----------|
| Ward | Increase in within-cluster variance | Default for compact spherical clusters; only works with Euclidean |
| Average | Mean of all pairwise distances | Gene expression with correlation distance |
| Complete | Maximum pairwise distance | Tight clusters, avoids chaining |
| Single | Minimum pairwise distance | Elongated clusters (rare in bulk omics); chains badly with outliers |

**Parameter notes:**
- Ward + Euclidean is the safest default for sample clustering.
- Average + correlation distance is the standard for gene-expression module discovery.
- Single linkage is almost never the right choice for bulk-omics — it's prone to chaining (long thin clusters formed by stepping-stone outliers).

## K-means

Iterative refinement: pick k cluster centers, assign each sample to the nearest, recompute centers, repeat until convergence.

**Strengths:**
- Fast. Scales to 10⁶+ samples easily (especially MiniBatchKMeans).
- Simple interpretation: each cluster is "samples close to this centroid".
- Well-understood; available in every framework.

**Weaknesses:**
- Requires k upfront.
- Assumes roughly spherical, equal-variance clusters. Non-spherical structure gets butchered.
- Sensitive to initialization — different random seeds give different answers. Use `n_init ≥ 50` to mitigate.
- Forces every sample into a cluster, including outliers (which then distort the nearest centroid).
- Only meaningful with Euclidean distance.

**Variants:**
- **K-means++** initialization (default in scikit-learn): chooses initial centers spread out across the data, dramatically improves consistency.
- **MiniBatchKMeans**: stochastic-gradient-style; use when n > 10⁵ and you can tolerate a tiny accuracy loss.
- **K-medoids** (PAM): uses actual data points as centers; more robust to outliers, but slower.

## HDBSCAN

Density-based; identifies regions of high sample density separated by lower-density areas. Builds a hierarchical density tree and extracts stable clusters.

**Strengths:**
- Finds k automatically.
- Handles arbitrary cluster shapes (concave, ring-shaped, varying density).
- Marks low-density samples as noise (`label = -1`) instead of forcing them into a cluster.
- Deterministic (no random initialization).

**Weaknesses:**
- O(n log n) to O(n²) depending on implementation; gets slow above 50k samples.
- The `min_cluster_size` parameter is decisive and not obvious to set.
- Can label most of the data as noise if parameters are wrong.
- Not great for well-separated spherical clusters (k-means is faster for that case).

**Key parameters:**
- `min_cluster_size`: the smallest cluster you're willing to consider. Default 5; for n = 100 try 5-10, for n = 1000 try 20-30. The lower, the more clusters (and more noise).
- `min_samples`: the density threshold for being a "core" point. Default = `min_cluster_size`. Increasing makes the algorithm more conservative.
- `cluster_selection_epsilon`: cut the density tree at a specific density; usually leave unset (HDBSCAN picks the optimal).

## Gaussian Mixture Models (GMM)

Probabilistic: assume the data is a mixture of k Gaussian distributions; fit by EM. Each sample gets a probability of belonging to each cluster.

**Strengths:**
- Soft clustering — samples on the boundary between two clusters get partial membership.
- The probability distribution itself is informative (uncertainty quantification).
- More flexible than k-means: each cluster can have its own shape via the covariance matrix.

**Weaknesses:**
- Requires k upfront.
- Assumes Gaussianity. Real omics data rarely fits.
- Can overfit, especially with `covariance_type = "full"` and many features.
- Sensitive to initialization.

**Covariance types** (scikit-learn `GaussianMixture(covariance_type=...)`):

| Type | Cluster shape |
|------|--------------|
| `full` | Each cluster has its own full covariance matrix (most flexible, most parameters) |
| `tied` | All clusters share one full covariance (same shape, different positions) |
| `diag` | Diagonal covariance per cluster (features uncorrelated within cluster) |
| `spherical` | Single variance per cluster (basically k-means with soft assignments) |

Default to `tied` or `diag` for omics work — `full` overfits unless you have a lot of samples.

## When to compare multiple methods

For exploratory work or when results are critical (going into a paper), run multiple algorithms and check agreement:

```python
from sklearn.metrics import adjusted_rand_score

labels_h  = hierarchical_clustering(X, n_clusters=4)[1]
labels_k  = kmeans_clustering(X, n_clusters=4)[0]
labels_g  = gmm_clustering(X, n_clusters=4)[0]

ari_hk = adjusted_rand_score(labels_h, labels_k)
ari_hg = adjusted_rand_score(labels_h, labels_g)
```

ARI above 0.7 between methods → robust clustering. Below 0.5 → the methods are seeing different things and you should investigate why before drawing conclusions.

## Scenarios

**"500 samples, gene expression, no idea about subtypes."**
Hierarchical + correlation distance + cut at k = 2-10 from the dendrogram.

**"50,000 samples, expect 5 subtypes."**
K-means with k = 5, `n_init = 50`. Run PCA to 50 components first.

**"200 samples, expect outliers from batch effects."**
HDBSCAN with `min_cluster_size = 10`. The `-1` labels are your outliers.

**"Soft assignments needed for downstream regression."**
GMM with `covariance_type = "tied"`.

**"Gene module discovery on 5000 genes × 50 samples."**
Transpose to 5000 × 50, hierarchical + correlation, average linkage, cut the gene tree at heights producing 10-30 modules. WGCNA is probably what you actually want here.
