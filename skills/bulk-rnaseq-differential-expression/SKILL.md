---
id: "skill_029ab7d5d19c46458aa423dcebc8cda0"
name: "bulk-rnaseq-differential-expression"
display-name: "Bulk RNA-seq DE Methodology and Interpretation"
short-description: "Methodology and interpretation guide for differential expression analysis of bulk RNA-seq: FDR vs raw p, LFC thresholds, common errors, statistical pitfalls. Use this before or alongside a DE pipeline skill — it covers the *why* behind the cutoffs and the *what could go wrong* that no pipeline tool checks for you."
category: "methodology"
keywords: "differential expression, RNA-seq, padj, FDR, log2 fold change, multiple testing, Benjamini-Hochberg, effect size, statistical interpretation, methodology"
version: "1.0"
last-updated: "2026-05-20"
---

# Bulk RNA-seq Differential Expression: Methodology and Interpretation

This skill is the **methodology companion** to the DE pipeline skills (DESeq2, edgeR, limma-voom). It does not run an analysis. It tells you *which numbers to trust, which thresholds to apply, and which interpretation errors keep showing up in published papers and internal reports*.

Use this **before** committing to a filter, **after** getting your results table and *before* doing pathway enrichment, and **whenever a reviewer asks "why did you use that cutoff"**.

## When to Use This Skill

✅ **Use this skill when you need to:**
- Decide which p-value column to filter on (and why never the raw one)
- Choose a log2 fold change cutoff appropriate for your study type
- Interpret a "significant" gene list — is it actually meaningful biologically?
- Diagnose a result that looks suspicious (zero hits, thousands of hits, weird directionality)
- Audit someone else's DE analysis or replicate it from a methods section
- Write a methods section that doesn't get pushed back at review

❌ **Don't use this skill for:**
- Actually running DESeq2 / edgeR / limma — use [bulk-rnaseq-counts-to-de-deseq2](../bulk-rnaseq-counts-to-de-deseq2/SKILL.md) or its edgeR/limma equivalents.
- Single-cell DE — different statistics (Wilcoxon, MAST), different multiple-testing burden, different effect-size dynamics.
- Pathway/GSEA interpretation — that's [functional-enrichment-from-degs](../functional-enrichment-from-degs/SKILL.md).
- Power calculations for experimental design — that lives in the experimental-design skills.

If you arrived here looking for code, you're in the wrong place. This is a reference for thinking, not running.

## Quick Start

Three rules you can apply in 30 seconds:

```python
# 1. Filter on adjusted p-value, never raw p.
significant = results[(results["padj"] <= 0.05) & (abs(results["log2FoldChange"]) >= 1)]
```

```r
# 2. The R equivalent (DESeq2 / edgeR / limma columns differ — see below).
sig <- subset(res, padj <= 0.05 & abs(log2FoldChange) >= 1)        # DESeq2
sig <- subset(res, FDR  <= 0.05 & abs(logFC)          >= 1)        # edgeR
sig <- subset(res, adj.P.Val <= 0.05 & abs(logFC)     >= 1)        # limma
```

```
# 3. When someone says "p < 0.05" in a transcriptomics context, they almost
#    always mean padj < 0.05. Confirm before doing anything.
```

If you take nothing else away: *adjusted p-values, study-appropriate LFC threshold, inclusive inequalities by default*.

## Installation

This skill is methodology-only — no packages to install. The references are read-and-think, not exec-and-output.

## Inputs

**Required to think clearly about your results:**

- **A results table** from any of the standard tools: DESeq2 (`baseMean`, `log2FoldChange`, `lfcSE`, `pvalue`, `padj`), edgeR (`logFC`, `logCPM`, `PValue`, `FDR`), limma-voom (`logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`).
- **The design and method** that produced it. Without these you can't judge whether a 1.4× LFC is meaningful or noise.

**Helpful context:**

- **Sample size per group** — n = 3 vs n = 30 changes how much you trust borderline padj values.
- **Tissue / cell type** — primary tumor heterogeneity dilutes effect sizes; cell-line knockouts produce dramatic LFCs.
- **Whether the study is hypothesis-generating or confirmatory** — a screen tolerates more false positives than a validation list.

## Outputs

There are no files. This skill produces:

- A **defensible significance filter** (padj cutoff + LFC threshold + rationale).
- An **interpretation** of the resulting gene list: how many up vs down, whether the count is plausible for the study, whether headline genes are well-supported.
- A **methods-section paragraph** that captures what was actually done and why.

## Clarification Questions

**⚠️ CRITICAL: ASK THIS FIRST.**

1. **Which DE tool produced the table, and is the column you're filtering on the *adjusted* p-value?** Tool-specific names: DESeq2 → `padj`; edgeR → `FDR`; limma → `adj.P.Val`. If the column says `pvalue`/`PValue`/`P.Value` (no "adj"/"FDR" prefix), stop — you're about to filter on raw p-values and call thousands of false positives significant.

2. **What is the study type and tissue?** Cell-line knockouts vs primary tumors vs in-vivo tissue have wildly different expected LFC magnitudes. A 1.3× LFC in a noisy in-vivo dataset can be a real, replicable effect; the same 1.3× in a cell-line experiment is probably noise.

3. **Hypothesis-generating or validation list?** A discovery screen feeding follow-up experiments can use padj < 0.1; a list going into qPCR or a target panel should use padj < 0.05 *and* a moderate LFC threshold.

4. **What sample size per group did the experiment use?** Below n = 4 per group, padj values near the cutoff are unstable — be more conservative with LFC. Above n = 30, the test becomes powerful enough to detect tiny effects that may not be biologically interesting.

5. **Are you about to do pathway enrichment?** GSEA uses the full ranked list (no cutoff) — go to [functional-enrichment-from-degs](../functional-enrichment-from-degs/SKILL.md). ORA uses a significant-gene list — apply this skill's guidance to build that list first.

## Why Adjusted P-values

When you test one hypothesis at α = 0.05, you accept a 5% chance of a false positive. When you test 20,000 genes simultaneously, even if *no* genes are truly differential, you expect 0.05 × 20,000 = 1,000 false-positive "hits".

Adjusted p-values (also called q-values, FDR, or padj depending on the field) control this multiple-testing problem. The **Benjamini-Hochberg procedure** (Benjamini & Hochberg, 1995) is the standard:

- Sort the p-values from smallest to largest.
- For the i-th smallest p-value out of m total tests, multiply by m/i.
- The result is the **expected proportion of false positives** among genes with that padj or smaller.

A padj cutoff of 0.05 means: among the genes you call significant, ≤ 5% are expected to be false positives. This is fundamentally different from raw p < 0.05, which is per-gene.

**Concrete:** if you have 20,000 genes tested, padj < 0.05 with 500 hits → expected ~25 false positives. Raw p < 0.05 with 500 hits → expected ~1,000 false positives (more than the hit list itself).

### Common conflations

| Term | What it means |
|------|---------------|
| `pvalue` / `P.Value` / `PValue` | Raw p-value, **never use for filtering** |
| `padj` / `adj.P.Val` / `FDR` / `q-value` | Benjamini-Hochberg-adjusted, the one you filter on |
| "p < 0.05" in DE context | Almost always means padj < 0.05 — *confirm* |
| "FDR 5%" | padj < 0.05 |
| Bonferroni | A more conservative correction; rarely used in DE because it sacrifices too much power |

### When raw p is acceptable

Almost never. The two niche cases:
- **Pre-registered single-gene hypotheses**: if you stated up front "we will test only TP53" and tested only one gene, no correction is needed.
- **Permutation-based methods** that compute family-wise error rates internally and don't expose per-gene padj. Rare in standard bulk DE workflows.

## Why Log2 Fold Change Threshold

`padj` controls false discovery. It does not, on its own, tell you whether a hit is **biologically meaningful**.

With a large sample size, you will get a tiny `padj` on a gene that changes by 1.05×. That gene technically passed your statistical test but is unlikely to be functionally relevant. Layering a |log2FC| ≥ 1 threshold (= 2-fold) on top of `padj < 0.05` filters out small-effect noise.

### LFC thresholds by study type

| Study | Typical |log2FC| cutoff | Rationale |
|-------|------------------------|-----------|
| Cell line, knockout vs WT | ≥ 1 (2×) to ≥ 2 (4×) | Knockouts produce large, clean effects |
| Cell line, drug treatment | ≥ 1 (2×) | Standard pharmacology screen |
| Primary tissue, treatment | ≥ 0.5 (1.4×) to ≥ 1 (2×) | Heterogeneity dilutes effects |
| In-vivo, disease vs healthy | ≥ 0.5 (1.4×) | Many real effects are modest; cohort variance is high |
| Time-course early timepoints | ≥ 0.3 (1.2×) | Transcriptional cascades build over time |
| Pathway / GSEA input | no cutoff | GSEA uses the full ranked list |

### When to test against a non-zero null

DESeq2 supports `lfcThreshold = 1` directly: it tests H₁: |LFC| > 1 against H₀: |LFC| ≤ 1. This is statistically more rigorous than the post-hoc `abs(logFC) > 1` filter — the p-value already accounts for the LFC cutoff. Worth using when the LFC magnitude is the main thing you care about (e.g., translational biomarker work).

For most exploratory analyses, the post-hoc filter is fine. Just document it.

## How to Interpret Your Result

After running DE and applying your cutoffs, do these sanity checks:

1. **Count the up vs down hits.** Wildly asymmetric (e.g., 500 up, 5 down) often indicates a normalization problem, library size confounding, or a global expression shift that the size-factor normalization didn't capture. Both directions usually have at least some hits.

2. **Look at the top 10 by padj.** Are any of them genes you would expect to change in this condition? If none are, either the comparison is wrong (reference level inverted), the experiment didn't work, or your gene-symbol mapping is off.

3. **Check headline LFCs are sensible.** A 12× upregulation of a constitutive gene like GAPDH is a red flag. Run the dispersion plot, check PCA — there may be an outlier sample dominating the variance.

4. **PCA on the significant-gene set.** Do samples cluster by condition when you restrict to your significant list? They should. If they don't, your "significant" list is mostly noise.

5. **Plot specific genes.** `DESeq2::plotCounts(dds, gene = "TP53", intgroup = "condition")` — does the per-sample pattern match the LFC direction? Two outlier samples driving a "significant" call is common and worth catching before publication.

## Common Issues

| Error | What's wrong | Fix |
|-------|--------------|-----|
| Filtering on `pvalue` not `padj` | Counts thousands of false positives as hits | Always use the FDR/padj column |
| Reporting raw p-values in a paper as "p < 0.05" | Ambiguous, often interpreted as padj | Say "padj < 0.05 (Benjamini-Hochberg)" explicitly |
| Comparing LFC magnitudes across tools | DESeq2 (shrunk), edgeR (MLE), limma (moderated) are not directly comparable | Note the method and shrinkage when comparing |
| Using shrunken LFC for hypothesis testing | Shrinkage biases LFC toward zero; pvalue is unchanged but reported effect size is smaller than reality | Use unshrunk LFC + SE for effect-size claims; shrunk LFC for plots and ranking |
| Concluding "no DE" because 0 hits at padj < 0.05 | Power could be low; the signal could be real but undetected | Inspect PCA, dispersion, and report effect sizes regardless |
| LFC threshold copied from a different study type | Cell-line thresholds applied to tissue data discard real biology | Pick a threshold that matches your study type; document it |
| Reporting fold change without noting log base | "5-fold change" vs "log2FC of 5" differ enormously | Always say "log2 fold change of X" or "X-fold (linear)" |
| Including padj-NA genes in counts | DESeq2 sets padj=NA for low-mean genes (intentional) | Filter `!is.na(padj)` before counting |
| Comparing significant-gene *lists* across studies | Different filters, different sample sizes, different platforms | Use ranked-list overlap (Spearman, GSEA-style) instead |
| Mistaking direction of LFC | `treated_vs_control` has positive LFC = higher in treated | Read `resultsNames(dds)` carefully; `relevel()` if needed |
| Counting Ensembl IDs without version stripping | `ENSG00000123456.7` and `ENSG00000123456` won't match | Strip `.\d+$` before joining to annotation tables |
| Comparing absolute hit counts across studies | More samples → more power → more hits even with same effects | Compare overlap (Jaccard, RBO) not raw counts |

## Best Practices

- **Always use `padj` / FDR / `adj.P.Val`** for significance calls. Treat any analysis that filters on raw p as broken until proven otherwise.
- **Always pair padj with an LFC threshold** for hit lists. Use no LFC threshold for ranked-list GSEA inputs.
- **Always document both cutoffs** in methods sections, and report the count of hits at the chosen threshold.
- **Always check PCA + dispersion** before trusting any result. Garbage in, garbage out is real and uniformly underappreciated.
- **Always use the shrunken LFC for plots and rankings**, and the unshrunken LFC + standard error for headline effect-size claims with confidence intervals.
- **Always report the DE tool version and the design formula.** Mike Love's joke that "the design formula is more important than the gene list" is not entirely a joke.
- **Avoid the comparative-hit-count trap.** "Study A had 500 DEGs; study B had 50" tells you about sample size and cohort variance more than biology. Use rank-based comparisons.
- **Avoid reusing thresholds blindly across study types.** A threshold tuned for cell-line work is the wrong threshold for tissue work, and vice versa.

## Suggested Next Steps

1. **Run or re-run the DE analysis** with a defensible filter — see [bulk-rnaseq-counts-to-de-deseq2](../bulk-rnaseq-counts-to-de-deseq2/SKILL.md) for the DESeq2 pipeline.
2. **Functional enrichment on the result** — [functional-enrichment-from-degs](../functional-enrichment-from-degs/SKILL.md) for GSEA (full ranked list) and ORA (significant-gene list).
3. **Cluster the significant matrix** — [bulk-omics-clustering](../bulk-omics-clustering/SKILL.md) to look for subgroup structure.
4. **Write the methods section now**, while the choices are fresh. Specify the tool + version, design, reference level, multiple-testing correction, padj cutoff, LFC threshold, and whether you used shrinkage.

## Related Skills

- [bulk-rnaseq-counts-to-de-deseq2](../bulk-rnaseq-counts-to-de-deseq2/SKILL.md) — the DESeq2 pipeline this skill complements.
- [functional-enrichment-from-degs](../functional-enrichment-from-degs/SKILL.md) — downstream pathway/process interpretation.
- [bulk-omics-clustering](../bulk-omics-clustering/SKILL.md) — cluster samples/genes on the result matrix.

## References

- `references/fdr_intuition.md` — what Benjamini-Hochberg actually does, with a worked example.
- `references/effect_size_thresholds.md` — LFC threshold reasoning by study type.
- `references/interpretation_pitfalls.md` — extended catalogue of the errors above, with concrete examples.
- `references/method_columns.md` — the column names DESeq2 / edgeR / limma use for the same quantities.

**Primary citations:**

- Benjamini Y, Hochberg Y (1995). *Controlling the false discovery rate: a practical and powerful approach to multiple testing.* J. R. Stat. Soc. B 57: 289-300.
- Love MI, Huber W, Anders S (2014). *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.* Genome Biology 15: 550. DOI: 10.1186/s13059-014-0550-8
- Robinson MD, McCarthy DJ, Smyth GK (2010). *edgeR: a Bioconductor package for differential expression analysis of digital gene expression data.* Bioinformatics 26: 139-140. DOI: 10.1093/bioinformatics/btp616
- Ritchie ME et al. (2015). *limma powers differential expression analyses for RNA-sequencing and microarray studies.* Nucleic Acids Research 43: e47. DOI: 10.1093/nar/gkv007
- Schurch NJ et al. (2016). *How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use?* RNA 22: 839-851. DOI: 10.1261/rna.053959.115
