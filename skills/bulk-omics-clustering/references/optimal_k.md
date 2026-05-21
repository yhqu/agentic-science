# Choosing the Number of Clusters

Determining k is the hardest decision in clustering. Multiple methods exist, they often disagree, and the right answer is usually informed by biology rather than any single metric.

## Three principles

1. **Never trust a single method.** Compute several criteria and look for agreement.
2. **Prioritize silhouette.** It accounts for both cohesion and separation, and is the most reliable single number.
3. **Cross-check with biology.** A statistically optimal k that splits a known biological group in half is suspect. A k that aligns with known groups while having a slightly worse silhouette may still be the right answer.

## Methods

### Silhouette score (per-sample and per-k)

For each sample i:

- `a(i)` = mean distance from i to other samples in its own cluster.
- `b(i)` = mean distance from i to samples in the nearest *other* cluster.
- `silhouette(i) = (b - a) / max(a, b)`. Range: [-1, +1].

Average across samples to get the silhouette score for a given k.

| Score | Interpretation |
|-------|---------------|
| > 0.7 | Strong structure |
| 0.5-0.7 | Reasonable structure |
| 0.25-0.5 | Weak structure |
| < 0.25 | No substantial clustering — consider not clustering |

**Strengths:**
- Robust, well-understood.
- Per-sample scores identify miscategorized samples (negative silhouette = probably belongs to the other cluster).
- Works with any distance metric, any algorithm.

**Weaknesses:**
- Favors equal-sized, spherical clusters (k-means-like solutions).
- Expensive on very large datasets (O(n²) pairwise distances).

```python
from sklearn.metrics import silhouette_score
silhouette_score(X, labels)
```

### Elbow method (within-cluster sum of squares)

Plot WCSS (the k-means objective) vs k. Look for a "kink" where adding more clusters stops reducing WCSS meaningfully.

**Strengths:**
- Simple to compute and explain.
- Works directly with k-means.

**Weaknesses:**
- The "elbow" is often ambiguous or absent.
- Subjective: different people see different elbows.

Use the elbow as a sanity check rather than the primary criterion.

### Gap statistic

Compares WCSS for the actual data to WCSS for null-reference data (uniformly sampled from the bounding box). The optimal k maximizes the gap.

The Tibshirani et al. (2001) "1-standard-error rule" is the standard variant: pick the smallest k such that `gap(k) >= gap(k+1) - SE(k+1)`. This guards against overfitting to gap-statistic noise.

**Strengths:**
- Statistically principled. Can suggest k = 1 (no clustering exists).
- Less biased than elbow.

**Weaknesses:**
- Slow (bootstrap-style; many null samples needed).
- Unstable with small n.

### Calinski-Harabasz index

Ratio of between-cluster variance to within-cluster variance. Higher is better.

**Strengths:**
- Fast.
- Useful for screening many k values quickly.

**Weaknesses:**
- Like silhouette, favors compact, well-separated, spherical clusters.
- Can overestimate k.

### Davies-Bouldin index

Average similarity ratio between each cluster and its most-similar neighbor cluster. Lower is better.

**Strengths:**
- Fast.

**Weaknesses:**
- Sensitive to outliers.
- Often disagrees with silhouette.

### Bayesian Information Criterion (for GMM)

For Gaussian mixture models, fit at each k and compute BIC. Lower is better.

```python
from sklearn.mixture import GaussianMixture
bic = [GaussianMixture(n_components=k).fit(X).bic(X) for k in range(2, 16)]
```

**Strengths:**
- Principled for GMM specifically.
- Penalizes model complexity (guards against overfitting).

**Weaknesses:**
- Only applicable to GMM.
- Assumes Gaussianity is appropriate (often isn't for omics).

## Workflow

```python
from scripts.optimal_clusters import find_optimal_clusters

k_results = find_optimal_clusters(
    X, method="kmeans",
    k_range=range(2, 16),
    metrics=["silhouette", "calinski_harabasz", "davies_bouldin", "elbow"]
)

# Inspect the agreement across methods
print(k_results["recommendations"])
# {'silhouette': 4, 'calinski_harabasz': 4, 'davies_bouldin': 5, 'elbow': 4}

# Sanity-check the top candidates
for k in [3, 4, 5]:
    labels, _ = kmeans_clustering(X, n_clusters=k, n_init=50)
    stability = stability_analysis(X, n_clusters=k)
    print(f"k={k}: silhouette={silhouette_score(X, labels):.3f}, stability={stability['mean']:.3f}")
```

Pick the k where the multiple metrics agree *and* stability is high *and* biology makes sense.

## When metrics disagree

This is the rule, not the exception. Strategy:

1. **Plot all metrics across k.** Look for the same peak in silhouette and Calinski-Harabasz, the same elbow in WCSS, and the same minimum in Davies-Bouldin.
2. **Shortlist 2-3 candidate k values** (often clustered: e.g., 4, 5, 6).
3. **Test stability for each candidate.** Bootstrap resample, re-cluster, measure pairwise consistency.
4. **Visualize each candidate** in PCA-space colored by cluster. Do clusters look like real groups or arbitrary subdivisions?
5. **Apply the biological lens.** Are you getting clusters that match known groups? If you're finding 7 clusters and you only expect 3 treatment groups, the extra 4 may be batch effects, technical artifacts, or genuine subtypes worth investigating.

## What if no k is good?

Sometimes the data just isn't clustered. Silhouette < 0.25 across the entire k range, every method disagrees, stability is uniformly low — the answer is "this data is continuous, not discrete".

In that case:
- Report PCA + variance-axis interpretation instead of clusters.
- Use ordering (rank) rather than grouping for downstream analysis.
- Consider whether the question that led to clustering is actually answerable from this dataset.

## Heuristic upper bound on k

A common rule of thumb: k_max ≈ √(n/2). For n = 500, that's about 16. Higher k usually overfits — produces tiny clusters that won't replicate.

Minimum reasonable cluster size: ~5% of n, or 5 samples, whichever is larger.

## When k doesn't need to be chosen

- **Hierarchical clustering**: cut the dendrogram at multiple heights and report results at several k.
- **HDBSCAN**: automatic. Tune `min_cluster_size` instead.

## Reporting

In methods sections, always state:
- Which k-selection methods you ran.
- Which k you picked.
- Why (typically: "consensus across silhouette, Calinski-Harabasz, and bootstrap stability; aligned with the n known disease subtypes").

Never report "we chose k = N because it gave the highest silhouette" without also reporting what other k values looked like and why N was preferred.
