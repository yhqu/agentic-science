# What FDR Actually Controls

A short walkthrough of why you must adjust p-values in RNA-seq DE, what the Benjamini-Hochberg procedure does mechanically, and how to interpret the resulting `padj`/`FDR`/`adj.P.Val` number.

## The setup

You ran DE on 20,000 genes. The tool gave you 20,000 p-values, one per gene. You want to call a subset of genes "significant".

If you used raw p-values at α = 0.05, you would call as significant any gene with p < 0.05. The issue: under the null hypothesis that *no* genes are truly differential, p-values are uniformly distributed in (0, 1). So 5% of 20,000 = 1,000 genes would be called significant by chance alone. Your headline gene list would be mostly noise.

## What FDR controls

The **False Discovery Rate** is the expected proportion of false positives among the genes you call significant:

```
FDR = E[ false positives / (false positives + true positives) ]
```

A `padj` cutoff of 0.05 says: among the genes I call significant at this cutoff, no more than 5% are expected to be false positives.

This is fundamentally different from raw p, which is per-gene:
- **Raw p < 0.05** for gene X: under the null, this specific gene has at most a 5% chance of looking this differential by chance.
- **padj < 0.05** for gene X: the *set* of genes with padj ≤ 0.05 contains at most 5% false positives in expectation.

The shift from per-gene to per-list is the whole point. RNA-seq DE asks list questions.

## The Benjamini-Hochberg procedure

Given m p-values (one per gene), sorted ascending: p₁ ≤ p₂ ≤ ... ≤ pₘ.

For the i-th smallest p-value, the adjusted value is:

```
padj_i = min_{j ≥ i} { p_j × m / j }
```

In words: multiply each p-value by m/rank, then enforce monotonicity (a higher-ranked p-value can't have a smaller padj than its predecessor).

The `min` operator is what makes BH less conservative than Bonferroni: it lets a small p at rank i "pull down" the padj of a slightly larger p at rank i+1.

## Worked example

Five p-values: 0.001, 0.008, 0.020, 0.030, 0.500 (m = 5).

| Rank i | p_i | p_i × m/i | After monotonicity = padj |
|--------|-----|-----------|---------------------------|
| 1 | 0.001 | 0.001 × 5/1 = 0.005 | 0.005 |
| 2 | 0.008 | 0.008 × 5/2 = 0.020 | 0.020 |
| 3 | 0.020 | 0.020 × 5/3 = 0.0333 | 0.0333 |
| 4 | 0.030 | 0.030 × 5/4 = 0.0375 | 0.0375 |
| 5 | 0.500 | 0.500 × 5/5 = 0.500 | 0.500 |

At padj < 0.05, the first four are significant. At padj < 0.01 only the first is.

## What FDR does *not* tell you

- **It does not tell you which specific gene is a false positive.** The 5% is a *rate*, not a label.
- **It does not control familywise error.** That's Bonferroni's job. FDR is more powerful but allows some false positives.
- **It does not adjust for effect size.** A 1.01× change with `padj = 0.001` is still a tiny effect. Apply an LFC threshold separately.
- **It does not depend on which genes are tested as long as the test is valid.** If you pre-filter low-count genes (DESeq2 does this automatically via independent filtering), the BH correction operates on the kept set — this *increases* power because m is smaller.

## Independent filtering in DESeq2

DESeq2 sets `padj = NA` for genes whose mean expression is below an automatically chosen threshold. This is intentional:
- These genes have low power and would mostly contribute noise.
- Removing them shrinks m, which lowers the multiple-testing burden for the kept genes.
- The trade-off is well-characterized (Bourgon, Gentleman, Huber 2010).

When summing up significant genes, always exclude padj = NA:

```r
sum(res$padj < 0.05, na.rm = TRUE)
```

You can disable this with `results(dds, independentFiltering = FALSE)` if you want padj on every gene, but you will get fewer significant hits overall.

## Choosing a padj cutoff

| Cutoff | Use case |
|--------|----------|
| 0.10 | Hypothesis-generating screen feeding follow-up experiments |
| 0.05 | **Default for headline lists.** Reviewers expect this |
| 0.01 | Very small validation lists going into qPCR / Western / targeted panels |
| 0.001 | Almost never appropriate — too restrictive for transcriptomics |

The cutoff is not magic. It's a knob that trades sensitivity (recall) against precision. State the choice explicitly in methods and pick it for the question, not the headline number.

## When BH is the wrong correction

- **Highly correlated tests** (e.g., the same gene tested under many conditions in a time course): BH is conservative but still valid. There exist Benjamini-Yekutieli variants for positively dependent tests, but in practice they're rarely needed for standard DE.
- **You want familywise control**: use Bonferroni or Holm. Strict, lower power, only appropriate when even one false positive is catastrophic.
- **Single pre-specified hypothesis**: no correction needed.

## Common questions

**Why do some genes have a smaller padj than another with a smaller raw p?** The monotonicity step. After the `min` operator, padj is non-decreasing in rank.

**Why is the padj of my top gene larger than its raw p?** Always. padj = p × m/i, with i = 1 and m large, the inflation factor is m, then `min` may reduce it.

**Can padj be > 1?** No, it is capped at 1.

**What if some p-values are exactly equal?** Ties are handled by giving them the same padj (the smaller of the two BH-adjusted values).
