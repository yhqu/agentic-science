# Clustering Decision Guide

Decision trees for the choices that matter: algorithm, distance, k, dimensionality reduction, validation.

## Decision 1: Algorithm

```
Do you know how many clusters to expect?
│
├── No, exploratory
│   ├── Want a dendrogram? ─────────────► Hierarchical (Ward + Euclidean)
│   ├── Want outlier detection? ────────► HDBSCAN
│   └── No preference ──────────────────► Hierarchical (cut tree at multiple k)
│
└── Yes, k is approximately known
    ├── n > 5000 samples ────────────────► K-means
    ├── n 100-5000, want soft labels ───► GMM (covariance_type = tied or diag)
    ├── n 100-5000, hard labels ────────► K-means or Hierarchical (either works)
    └── Outliers expected ──────────────► HDBSCAN first to peel outliers, then k-means on the rest
```

## Decision 2: Distance metric

```
What type of data?
│
├── RNA-seq / proteomics / metabolomics, sample clustering
│   └── Need scale-invariant comparison?
│       ├── Yes (pattern matters, level doesn't) ─► Correlation distance
│       └── No (already normalized) ──────────────► Euclidean (z-score first)
│
├── RNA-seq gene clustering (module discovery)
│   └─────────────────────────────────────────────► Correlation + average linkage
│
├── Clinical / mixed features
│   └── Outliers present? ──── Yes ──────────────► Manhattan
│                              No ──────────────► Euclidean (z-score first)
│
└── Sparse high-dimensional (rare in bulk omics)
    └─────────────────────────────────────────────► Cosine
```

## Decision 3: Number of clusters (k)

```
What method are you using?
│
├── Hierarchical
│   └── Don't decide k now. Cut the dendrogram at multiple heights and report results at several k.
│
├── HDBSCAN
│   └── Automatic; tune min_cluster_size instead (start with 5-10 for n<500, 20-30 for n>1000).
│
└── K-means or GMM (require k upfront)
    │
    1. Compute silhouette, Calinski-Harabasz, elbow, Davies-Bouldin across k = 2..15.
    2. Shortlist 2-3 candidate k values.
    3. Bootstrap stability for each candidate.
    4. Visualize PCA colored by cluster at each candidate.
    5. Choose by: silhouette + stability + biological plausibility.
```

## Decision 4: Dimensionality reduction

```
How many features?
│
├── < 100 ─────────────► Skip PCA; cluster in original space.
├── 100-1000 ──────────► PCA optional; try both, compare silhouette.
└── > 1000 ────────────► Run PCA first; keep components covering 80-95% variance.
                         (Typically 20-50 PCs for bulk omics.)
```

UMAP is for visualization only. Never cluster on UMAP coordinates.

## Decision 5: Validation strategy

```
Available data?
│
├── No labels at all
│   ├── Always: silhouette + Davies-Bouldin or Calinski-Harabasz.
│   └── If results will be published: + bootstrap stability.
│
├── Some known labels (cell type, tissue, treatment group)
│   ├── Internal metrics as above.
│   └── + Adjusted Rand Index against the known labels.
│
└── Results going into a downstream decision
    └── Bootstrap stability is mandatory. < 0.7 means don't use the clustering.
```

## Putting it together

For most bulk-omics sample clustering tasks:

1. **Normalize** the matrix to a single scale (VST for RNA-seq, log-CPM, or z-score).
2. **PCA** to 20-50 components.
3. **Hierarchical clustering** with Ward + Euclidean for exploration.
4. **Inspect the dendrogram** and cut at 2-3 candidate k values.
5. **K-means** with `n_init = 50` at each candidate k.
6. **Compute silhouette + bootstrap stability** for each candidate.
7. **Visualize** PCA / UMAP with cluster colors.
8. **Characterize** clusters via top-feature analysis and pathway enrichment.
9. **Pick the k** that has good silhouette, high stability, and biological sense.
10. **Export** assignments, parameters, validation metrics.

## When clustering is the wrong tool

If after this entire workflow:
- All silhouettes are < 0.25.
- Stability across bootstraps is < 0.5.
- Visualizations show one continuous blob with no obvious groups.

→ the data is continuous, not discrete. Report PCA-component interpretation instead of clusters. Forcing discrete groupings on continuous biology is a common methodological failure that often leads to "clusters" that vanish in replication.

## Common decision scenarios

**Scenario A:** "200 patients, RNA-seq, want to find disease subtypes."
- Normalize (VST), z-score, PCA to 30 PCs.
- Hierarchical + Euclidean + Ward.
- Cut dendrogram at k = 2..6.
- Pick k by silhouette + stability + biological interpretation.

**Scenario B:** "10,000 cell line samples, expect 5 lineages."
- Normalize, z-score, PCA to 50 PCs.
- K-means with k = 5, `n_init = 100`.
- Validate with ARI against known lineage labels.

**Scenario C:** "500 tumors, suspect 2-3 outliers from batch effects."
- Normalize, PCA, HDBSCAN with `min_cluster_size = 20`.
- The `-1` labels are outliers — verify by manual inspection.
- Drop outliers, re-cluster the clean set with hierarchical or k-means.

**Scenario D:** "5000 genes × 50 samples, find co-expressed modules."
- Transpose to 5000 genes as rows.
- Filter low-variance genes (top 1000-2000 by variance).
- Hierarchical + correlation + average linkage.
- Cut at heights producing 10-30 modules.
- (WGCNA may be the better tool here; see the coexpression-network skill.)

**Scenario E:** "Patient cohort with overlapping subtypes."
- GMM with `covariance_type = "tied"`.
- Report soft membership probabilities, not hard labels.
- Use BIC to choose k.
