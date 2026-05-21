# Distance Metrics

The distance metric defines what "similar" means. Wrong metric, wrong clusters. Right metric, sensible clusters.

## Four practical choices

| Metric | Formula (samples a, b) | Range | When to use |
|--------|------------------------|-------|-------------|
| Euclidean | √Σ(aᵢ − bᵢ)² | [0, ∞) | Default for normalized continuous data |
| Manhattan (L1) | Σ\|aᵢ − bᵢ\| | [0, ∞) | Outlier-robust; high-dimensional |
| Correlation | 1 − Pearson(a, b) | [0, 2] | Gene expression *patterns* (shape matters, not magnitude) |
| Cosine | 1 − (a·b) / (‖a‖‖b‖) | [0, 2] | Sparse, directional, non-negative data |

## Euclidean

The straight-line distance. The natural choice once your features are on a comparable scale.

**Requires normalization.** If feature 1 is on a 0-10000 scale and feature 2 is on a 0-1 scale, feature 1 dominates the distance entirely. Z-score (subtract mean, divide by std) the data first, or use `sklearn.preprocessing.StandardScaler`.

**Sensitive to outliers.** Squared differences amplify large deviations. A single sample with an extreme value in one feature can swamp the distance pattern.

**Ward linkage requires Euclidean.** If you choose Ward, you implicitly choose Euclidean. The error message "Ward linkage requires Euclidean distance" is the most common HC failure mode.

## Manhattan (L1, city-block)

Sum of absolute differences. Like Euclidean but linear in the deviation instead of quadratic.

**Robust to outliers.** A 10× outlier contributes 10 to Manhattan but 100 to Euclidean.

**Better in high dimensions.** As dimensionality increases, all Euclidean distances tend toward the same value (curse of dimensionality). Manhattan suffers less.

**Use case.** Clinical / phenotypic data with mixed continuous features where you don't want a few outliers to dominate.

## Correlation

`1 − Pearson_correlation(a, b)`. Measures whether two samples / features follow the same pattern, regardless of absolute level.

**Scale-invariant.** Two samples with identical expression *patterns* but different overall expression levels have correlation distance ≈ 0. Useful when:
- Clustering genes by expression pattern across conditions (the "shape" of the gene's response matters; the absolute expression level may be confounded by gene length or sequencing depth).
- Clustering samples by *relative* expression profile (e.g., when batch effects shift overall expression but preserve patterns).

**Range: 0 (perfect correlation) to 2 (perfect anti-correlation).** A distance of 1 means uncorrelated.

**Watch for zero-variance features.** A constant feature has undefined correlation; pre-filter low-variance features before computing.

**Pairs well with hierarchical clustering, average linkage.** This combination is the bread-and-butter of gene-expression module discovery.

## Cosine

`1 − (a·b) / (‖a‖‖b‖)`. Measures angle between vectors, ignoring magnitude.

**For sparse, directional data.** Document clustering uses this for term-frequency vectors; it's less natural in bulk omics, where dense matrices are the norm.

**Mostly equivalent to correlation distance on centered data.** If you z-score features, cosine and correlation become almost the same.

**Use case in omics:** rare. Stick with Euclidean or correlation.

## When the choice matters most

For samples with similar expression patterns but different overall scales (one tissue type with higher housekeeping expression than another), Euclidean and correlation produce different clusters:

- Euclidean: groups samples by absolute expression level (often dominated by housekeeping or by depth-related effects).
- Correlation: groups samples by expression pattern (often the biologically meaningful axis).

A common mistake: clustering raw TPM values (not z-scored) with Euclidean distance and getting clusters that recapitulate library size rather than biology.

## Preprocessing requirements

| Metric | Z-score required? | Removes zero-variance features? | Notes |
|--------|-------------------|---------------------------------|-------|
| Euclidean | Yes | No | Otherwise feature scale dominates |
| Manhattan | Yes | No | Same reason |
| Correlation | No (inherently scale-invariant) | Yes (NaN otherwise) | Pre-filter `var > 0` |
| Cosine | No (magnitude-invariant) | Yes (fails on zero vectors) | Filter zero rows |

## Worked example

Three samples, two features (expression of geneA, geneB), comparing patterns:

|   | geneA | geneB |
|---|-------|-------|
| s1 |  10  |  20  |
| s2 |  20  |  40  |
| s3 |  30  |  10  |

By **Euclidean**:
- d(s1, s2) = √(100 + 400) ≈ 22.4
- d(s1, s3) = √(400 + 100) ≈ 22.4

Same distance: s1 is equally far from s2 (proportionally doubled) and s3 (different pattern). Euclidean does not distinguish.

By **correlation**:
- s1 and s2 have identical *pattern* (geneA < geneB, with B = 2A). Correlation ≈ 1, distance ≈ 0.
- s1 and s3 have opposite patterns (s1: B > A; s3: A > B). Correlation ≈ −1, distance ≈ 2.

Correlation captures the biology; Euclidean doesn't.

## Default recommendations

| Data | Distance |
|------|----------|
| RNA-seq normalized (TPM, VST), sample clustering | Euclidean (after z-score) or correlation |
| RNA-seq, gene clustering (module discovery) | Correlation |
| Proteomics (TMT, LFQ) normalized | Euclidean (after z-score) |
| Metabolomics intensities | Euclidean (after log + z-score) |
| Clinical data, mixed features | Manhattan |
| Anything you suspect has outliers | Manhattan or Correlation |

When unsure, compute silhouette scores under both Euclidean and correlation. The one with the higher silhouette is the more natural metric for your data.
