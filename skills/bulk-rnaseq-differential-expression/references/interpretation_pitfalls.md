# Interpretation Pitfalls

The errors that keep showing up — in published papers, in graduate-student analyses, in reviewer requests, and (lately) in agent-generated reports.

## 1. Filtering on raw p-value

The single most common mistake. Every DE tool exposes both raw and adjusted p-values, in adjacent columns:

| Tool | Raw | Adjusted |
|------|-----|----------|
| DESeq2 | `pvalue` | `padj` |
| edgeR | `PValue` | `FDR` |
| limma | `P.Value` | `adj.P.Val` |

Filtering on the raw column gives you a list dominated by false positives. Concrete: 20,000 genes tested, raw `p < 0.05` cutoff, even with no real signal → ~1,000 "significant" genes. With real signal, you get a hit list where ~5% per kilobase of list are noise.

**Fix:** Always confirm the column name has "adj" or "FDR" in it before filtering. When in doubt, print `colnames(res)` and pick deliberately.

## 2. Confusing pvalue and padj when reporting

"p < 0.05 in our DE analysis" is ambiguous. In RNA-seq context the audience will assume padj, but if you actually used raw p they'll read your paper wrong.

**Fix:** Write methods sections with full specificity: "Differentially expressed genes were defined as those with Benjamini-Hochberg-adjusted p-value < 0.05 and |log2 fold change| ≥ 1."

## 3. Asymmetric up/down hit counts

Discovery: 1,500 upregulated, 12 downregulated. Suspicious.

Real biology occasionally produces asymmetric responses, but extreme asymmetry usually means:
- A normalization problem (one condition has dramatically different library composition).
- A reference-level issue (you compared treatment to itself).
- A confounding batch effect that DESeq2's size-factor estimate didn't capture.
- An outlier sample pushing the median.

**Fix:** Re-check the design, run PCA on both transformed counts and the significant gene set, check `sizeFactors(dds)` for any value > 2 or < 0.5.

## 4. Shrunken LFC reported as the effect size

`lfcShrink()` pulls noisy LFCs toward zero. A gene with unshrunken LFC of 3 (high count, well-supported) shrinks barely; a gene with unshrunken LFC of 8 from low counts may shrink to 1.5. **The shrunken value is not the true effect size** — it's a posterior-mean estimate that trades bias against variance, optimized for ranking.

**Fix:**
- For headline numbers ("log2FC 1.4, padj 1e-5"): use the unshrunken `log2FoldChange` from `results()` with `lfcSE` as the standard error.
- For volcano plots and ranked GSEA: use shrunken values.

## 5. "No DE" because of zero hits at padj < 0.05

Zero hits can mean any of:
- The treatment really did nothing detectable at the bulk level.
- The experiment lacks power (n = 3 vs 3 is rough).
- Batch confounds dominate the variance.
- The reference level is inverted (you're testing self vs self).
- A pre-filter was too aggressive.

**Fix:** Relax the cutoff to padj < 0.1 to see if there's a signal at all. Inspect PCA. Plot expected positive controls (e.g., the perturbed gene itself in a knockdown). If those don't change, the analysis is broken.

## 6. Reusing LFC thresholds across study types

A 2-fold cutoff is reasonable for a cell-line knockout. The same 2-fold cutoff applied to an in-vivo human tumor cohort will throw away most of the biology. Tissue heterogeneity dilutes effect sizes; cohort variance further inflates noise floors. See [effect_size_thresholds.md](effect_size_thresholds.md).

**Fix:** Pick the LFC threshold from study type, not from the cutoff someone used in an unrelated paper.

## 7. Comparing significant-gene counts across studies

"We found 500 DEGs, they found 50, our analysis was more sensitive." Almost certainly wrong. Sample size, sequencing depth, choice of method, and cutoffs all dominate this difference.

**Fix:** Use rank-based comparisons — Spearman correlation of the LFCs, fGSEA enrichment of one study's top genes in the other study's ranked list, or rank-biased overlap. Absolute counts mean little.

## 8. Reporting fold change without log base

"5-fold change" → could mean linear 5× (log2FC ~ 2.32) or log2FC of 5 (linear 32×). The disagreement matters.

**Fix:** Pick a convention and say it: "log2 fold change of 2.3 (~5-fold linear)".

## 9. Counting padj = NA in hit lists

DESeq2 sets padj = NA for genes excluded by independent filtering. If you write:

```r
nrow(subset(res, padj < 0.05))   # padj NA evaluates to NA, then filtered out — OK
sum(res$padj < 0.05)             # WRONG — returns NA without na.rm = TRUE
```

**Fix:** `sum(res$padj < 0.05, na.rm = TRUE)` or `subset()`, which drops NA rows by default in logical filtering.

## 10. Direction of fold change reversed

`log2FoldChange > 0` means upregulated in the *numerator* of the contrast. The numerator is the non-reference level for coefficient-form extraction:

```r
resultsNames(dds)
# "condition_treated_vs_control"   <-- "treated_vs_control": treated is numerator
res <- results(dds, name = "condition_treated_vs_control")
# log2FC > 0 means treated > control
```

A common mistake: relevel reference to `treated`, then report the table as "log2FC > 0 means treated up" — but now control is non-reference, so log2FC > 0 means control > treated.

**Fix:** Run `levels(dds$condition)` after relevel, confirm the reference, and write a sentence next to your code: "Positive log2FC indicates higher expression in *X* compared to *Y*."

## 11. Ensembl IDs not matching annotation tables

Ensembl IDs often arrive with version suffixes: `ENSG00000123456.7`. Annotation tables and downstream tools usually expect the unversioned ID. Joining the two without stripping the suffix loses ~all rows.

**Fix:**
```r
rownames(res) <- sub("\\.\\d+$", "", rownames(res))
```
And document the choice — sometimes version is meaningful (e.g., gene-model updates) and you should keep it.

## 12. Mixing DESeq2 / edgeR / limma LFCs

Each tool produces LFCs from a different statistical model:
- **DESeq2** (with `lfcShrink`) gives a posterior estimate, shrunken toward zero for low-count genes.
- **edgeR** gives an MLE estimate; with `glmTreat` you get effects against a threshold.
- **limma-voom** gives a moderated estimate from an empirical-Bayes shrinkage of variances.

These are not directly comparable. A gene with DESeq2 shrunken |LFC| = 0.7 may have edgeR |LFC| = 1.3 and limma |LFC| = 1.1, and all three are correct for their respective models.

**Fix:** When comparing across tools, compare ranks, not magnitudes. Or rerun the same data through all three and trust the consistent calls (Schurch et al. 2016).

## 13. Treating a low-padj, low-LFC gene as meaningful

`padj = 1e-12, log2FC = 0.3` is statistically significant and biologically tiny. With large n, you'll get many such hits.

**Fix:** Always pair padj with an LFC threshold. The "highly significant" framing in literature usually implies both small padj *and* substantial LFC.

## 14. Ignoring outlier samples in dispersion plots

`plotDispEsts(dds)` shows the gene-wise dispersion estimates against the fitted trend. If most points sit far above the trend, you have either:
- A real biological-variance situation (primary tumors, patient samples).
- An unmodeled batch effect.
- An outlier sample.

DESeq2's Cook's distance filter handles single outlier observations on a per-gene basis. A whole outlier *sample* is a different problem — its size factor may be off, or its library prep may be different.

**Fix:** PCA the samples (`plotPCA(vst(dds, blind = TRUE))`). If one sample sits in PC-space far from its group, investigate the QC trace; consider rerunning without it.

## 15. Using `summary(res)` numbers without checking thresholds

```r
summary(res)
# out of 14000 with nonzero total read count
# adjusted p-value < 0.1
# LFC > 0 (up)     : 1024, 7.3%
```

The "0.1" is the default alpha used for the *summary* table only — not necessarily the cutoff you want to report. The percentage is among genes with non-NA padj, not the original 20,000.

**Fix:** Compute your own numbers from the table at your chosen cutoff:
```r
sig <- subset(res, padj < 0.05 & abs(log2FoldChange) >= 1)
nrow(sig); sum(sig$log2FoldChange > 0); sum(sig$log2FoldChange < 0)
```

## 16. Reporting `padj < 0` or numbers that round to zero

A `padj` of 1e-300 in your table is essentially "computer says zero". Don't report as "p = 0" — say "padj < 1e-100" or similar. Most journals will reject "p = 0" formatting.

## 17. Missing replicate-level reporting

A methods section that says "n = 5" without specifying whether that's biological or technical replicates is incomplete. DESeq2 assumes biological replicates (independent samples from independent organisms or independent biological preparations). Technical replicates (re-sequencing the same library) provide no information about dispersion.

**Fix:** Specify "biological replicates (n = 5 per group, independently derived from individual donors)" or equivalent.

## 18. Conflating GSEA input with ORA input

| Method | Input |
|--------|-------|
| Over-Representation Analysis (ORA) | A list of significant genes + background (all tested genes) |
| Gene Set Enrichment Analysis (GSEA / fGSEA) | The full ranked list of genes by LFC or test statistic, no cutoff |

If you apply your padj + LFC cutoff and then run GSEA on the resulting list, you have done ORA, not GSEA, and you've thrown away the ranking signal.

**Fix:** GSEA needs the full ranked list. ORA needs a cutoff-filtered list + a sensible background.

## 19. Repeatedly trying cutoffs until you "get a result"

This is p-hacking applied to filtering. If you try padj < 0.05, then 0.1, then |LFC| ≥ 0.5, then 0.3, until the list contains the gene you wanted to highlight — your analysis is no longer hypothesis-driven and the resulting "significance" claims are inflated.

**Fix:** Pre-register the cutoff from study type (see [effect_size_thresholds.md](effect_size_thresholds.md)) or write it into the analysis plan before looking at results. If you must adjust post-hoc, say so transparently.

## 20. Not reporting the design formula

The design formula tells the reader (and reviewers, and replicators) what was actually modeled. `~ condition` and `~ batch + condition` give different LFCs and different padj values for the same data. Mike Love repeatedly points out that the design is more important than the gene list.

**Fix:** Always report `design(dds)` in methods, alongside the contrast extracted.
