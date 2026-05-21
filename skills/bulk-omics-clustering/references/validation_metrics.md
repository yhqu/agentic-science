# Cluster Validation Metrics

Three families: internal (no labels), external (compared to known labels), stability (compared to perturbed re-clusterings).

## Internal validation

Computed from the data and the cluster labels alone — no external truth required.

### Silhouette score

Per-sample: how similar to own cluster vs the nearest other cluster.

```
s(i) = (b(i) - a(i)) / max(a(i), b(i))
a(i) = mean distance from i to other members of its cluster
b(i) = mean distance from i to nearest other cluster
```

Range: [-1, +1].

| Average silhouette | Interpretation |
|--------------------|---------------|
| > 0.7 | Strong, well-separated clusters |
| 0.5-0.7 | Reasonable clusters, some overlap |
| 0.25-0.5 | Weak structure |
| < 0.25 | No substantial clustering structure |

**Per-sample silhouette plot** is more informative than the average. Negative values flag samples likely belonging to a different cluster. Plot it as a horizontal bar chart sorted by cluster and within-cluster silhouette — it makes mismatched samples obvious.

### Davies-Bouldin index

Average across clusters of the ratio "within-cluster spread / between-cluster separation".

Lower is better. Values under 1.0 suggest reasonable separation; over 1.5 suggests overlap.

```python
from sklearn.metrics import davies_bouldin_score
davies_bouldin_score(X, labels)
```

Sensitive to outliers — one stray sample within a cluster inflates the within-cluster spread.

### Calinski-Harabasz index

Variance ratio: (sum of squares between clusters / sum of squares within clusters) × (n - k) / (k - 1).

Higher is better. Useful for comparing across different k values for the same dataset.

```python
from sklearn.metrics import calinski_harabasz_score
calinski_harabasz_score(X, labels)
```

Favors compact spherical clusters; biased toward k-means-friendly solutions.

### Within-cluster sum of squares (WCSS)

The k-means objective. Decreases monotonically with k (so the *value* is uninformative on its own), but the *rate of decrease* drives the elbow method.

## External validation (when labels are available)

You sometimes have known labels — cell types, tissues, treatment groups — and want to check whether clustering recovers them.

### Adjusted Rand Index (ARI)

Measures pairwise agreement between two label sets, adjusted for chance.

Range: [-1, +1].
- 1.0: perfect agreement.
- 0.0: random chance.
- < 0: worse than random (rare).

```python
from sklearn.metrics import adjusted_rand_score
adjusted_rand_score(true_labels, predicted_labels)
```

ARI > 0.7 means the clustering closely matches known groups. 0.3-0.7 suggests partial recovery (perhaps the clustering is finding subtypes within known groups). < 0.3 means the clustering has discovered something orthogonal to your labels — could be batch effects, a real new axis of variation, or noise.

### Normalized Mutual Information (NMI)

Information-theoretic version of the same idea. Scaled to [0, 1].

```python
from sklearn.metrics import normalized_mutual_info_score
normalized_mutual_info_score(true_labels, predicted_labels)
```

Similar interpretation to ARI; ARI is more commonly reported.

### Fowlkes-Mallows index

Geometric mean of precision and recall for pairwise cluster assignment. [0, 1].

```python
from sklearn.metrics import fowlkes_mallows_score
fowlkes_mallows_score(true_labels, predicted_labels)
```

Less common than ARI in practice; report when explicitly requested.

## Stability validation

Tests whether your clusters are reproducible under perturbations of the input. Critical for any clustering that will drive a downstream decision.

### Bootstrap stability

1. Resample 80% of samples without replacement.
2. Re-cluster.
3. Map new labels to old via maximum overlap (e.g., Hungarian algorithm).
4. Compute the fraction of sample pairs that retain the same "same / different cluster" relationship.
5. Repeat 100-200 times.

Mean stability:
- > 0.85: robust clusters; can trust for downstream decisions.
- 0.7-0.85: reasonable; report stability alongside any claims.
- < 0.7: unreliable; reconsider k, algorithm, or whether clustering is appropriate.

Stability often disagrees with internal metrics — high silhouette but low stability means the clustering is sharp but not reproducible. Trust stability more for decisions.

### Co-clustering matrix

Run k-means 100 times with different random seeds, count how often each pair of samples ends up in the same cluster. A heat-map of this matrix should show clean block-diagonal structure if clustering is stable.

### Subsampling instability

Drop 1, 2, 5, 10 random samples in turn; re-cluster; check if the rest of the assignments change. If they do, the clustering is unstable.

## When metrics disagree

Almost always they will. Strategies:

- **Silhouette + stability** is the most informative pair. Strong silhouette and high stability → publish-quality clusters. Strong silhouette, low stability → probably overfit; report the silhouette but caveat.
- **Internal metrics across k**: pick k where multiple metrics peak.
- **ARI with known labels**: an ARI of 1.0 means your clustering is reproducing exactly what you already knew — not necessarily a *new* finding. An ARI of 0.5 with biological interpretation can be the more interesting result.

## Required reporting

For any clustering analysis that will be cited:

- Silhouette score (mean and per-cluster).
- Davies-Bouldin or Calinski-Harabasz (either or both).
- Adjusted Rand Index against any known labels.
- Bootstrap stability (mean ± SD across 100 bootstraps).
- A per-sample silhouette plot.
- A PCA / UMAP visualization colored by cluster.

Anything less is opaque to reviewers.

## Common pitfalls

- **Silhouette of 1.0** — suspicious. Usually means one cluster of size 1, or a degenerate solution. Inspect cluster sizes.
- **Calinski-Harabasz absurdly high** — same warning. Often signals that the data has been over-reduced to a degenerate space.
- **ARI = 1 with all known labels** — clustering rediscovered what you put in. Either celebrate (everything works) or worry (you trained on the labels by accident).
- **Stability > 0.95** — usually means k is too small to capture real structure. Try k+1.
- **Reporting only the average silhouette** — hides cluster-specific quality. Show the per-cluster breakdown.
