# Log2 Fold Change Thresholds by Study Type

`padj` answers "is this gene's change unlikely to be random?". An LFC threshold answers "is this gene's change large enough to care about?". These are different questions and you usually want both filters.

## What "log2 fold change" means

The expression ratio between two conditions, on the log₂ scale:

```
log2FC = log2( mean_treated / mean_control )
```

| log2FC | Linear fold change | Direction |
|--------|--------------------|-----------|
|  3 | 8× up | strong up |
|  2 | 4× up | clear up |
|  1 | 2× up | moderate up |
|  0.5 | ~1.4× up | small up |
|  0 | unchanged | — |
| −0.5 | ~1.4× down | small down |
| −1 | 2× down | moderate down |
| −2 | 4× down | clear down |

When you write code like `abs(log2FoldChange) >= 1`, you mean "at least 2-fold in either direction".

## Why an LFC threshold matters

With enough samples, the test becomes powerful enough to detect changes of 1.05×. Such a gene has a clean `padj` but is unlikely to be biologically interesting. Without an LFC threshold, your significant-gene list will be padded with statistically detectable but functionally trivial hits.

A study with **n = 100 per group** can produce hundreds of genes at padj < 0.05 with LFC < 0.3. Those hits are real (the test is correct), but they likely reflect minor cellular bookkeeping or low-level cross-talk rather than the biology you're after.

## Thresholds by study type

### Cell line, genetic perturbation (knockout, knockdown, overexpression)

- **Typical |log2FC| cutoff:** 1 (2×) to 2 (4×).
- **Why:** Knockouts produce dramatic, clean transcriptional consequences. A "real" downstream effector usually shifts by ≥ 2×. Below 1.5× often reflects compensatory pathways or pleiotropic noise.

### Cell line, drug treatment

- **Typical |log2FC| cutoff:** 1 (2×).
- **Why:** Standard pharmacology. Drugs that "work" at the transcriptional level produce 2-10× shifts in immediate response genes (e.g., dex-treated airway → 4-8× shift in SERPINA1, FKBP5).

### Primary tissue, treatment or perturbation (in vivo)

- **Typical |log2FC| cutoff:** 0.5 (1.4×) to 1 (2×).
- **Why:** Tissue is a mixture of cell types. The cell type that responds gets diluted by the cell types that don't, so the apparent LFC in bulk RNA-seq is *always* smaller than what you'd see in the responding cell type alone. 1.4× in bulk tissue can reflect 4-5× in the relevant subpopulation.

### In-vivo disease vs healthy cohort

- **Typical |log2FC| cutoff:** 0.5 (1.4×).
- **Why:** High between-individual variance and cell-composition differences dilute biological signal. Effects of 1.3-1.5× on inflammatory or immune genes are routinely real and replicable across cohorts. Demanding |log2FC| ≥ 1 in clinical bulk RNA-seq can discard most of the actual biology.

### Time course, early timepoints

- **Typical |log2FC| cutoff:** 0.3 (1.2×) to 0.5 (1.4×).
- **Why:** Transcriptional responses are cascades. At 15-30 minutes post-stimulus, even strong effectors may show only 1.2-1.5× shifts because the protein-level response hasn't yet driven full transcriptional reprogramming.

### Tumor vs adjacent normal

- **Typical |log2FC| cutoff:** 1 (2×) for headline calls.
- **Why:** Real cancer biology can produce 10-100× changes (e.g., ER target genes in ER+ breast cancer), so 2× is a sensible floor. Be wary of tumor purity confounding — low-purity tumors look more like normal and dilute every effect.

### GSEA / fGSEA / pre-ranked enrichment input

- **Typical |log2FC| cutoff:** **none**.
- **Why:** GSEA uses the *full ranked list*, not a cutoff. Filtering before GSEA throws away the signal at the bottom of the ranks that the algorithm needs to estimate the null. Pass the unfiltered shrunken-LFC ranks straight in.

## Hard-threshold testing vs post-hoc filtering

Two ways to apply an LFC threshold:

1. **Post-hoc filter** (the common approach):
   ```r
   res <- results(dds)
   sig <- subset(res, padj < 0.05 & abs(log2FoldChange) >= 1)
   ```
   Fast, simple, defensible.

2. **Hard-threshold test** (statistically more rigorous):
   ```r
   res <- results(dds, lfcThreshold = 1, altHypothesis = "greaterAbs")
   sig <- subset(res, padj < 0.05)
   ```
   The Wald test is recomputed against the null H₀: |LFC| ≤ 1 rather than H₀: LFC = 0. The padj already accounts for the cutoff. Slightly more conservative; the right call when LFC magnitude is the primary outcome (translational biomarker panels).

The post-hoc filter is fine for most analyses. Use the hard-threshold test when you'll be asked "is this effect actually ≥ 2-fold?" in a regulatory context.

## What about shrunken LFCs?

DESeq2's `lfcShrink()` (apeglm, ashr) pulls low-count genes' LFCs toward zero proportionally to their standard error. Two consequences:

- A gene with shrunken |LFC| < 1 might have an unshrunken |LFC| > 1, and vice versa rarely.
- Filtering on shrunken LFC is more conservative and produces cleaner gene lists for visualization.

Recommended:
- **For headline filter** (the "X significant genes" number in the paper): use unshrunken LFC (with its SE).
- **For ranked-list inputs** (GSEA): use shrunken LFC, full list, no cutoff.
- **For plot annotations** (volcano top genes): use shrunken LFC ranks.

## Common errors

- **Copying a cell-line threshold to a tissue study.** Discards real biology.
- **Demanding |log2FC| ≥ 2 in an n=3 vs n=3 design.** Low power; you'll see 5 hits and call it "no signal".
- **Confusing log2FC with linear fold change.** "A 5-fold change" probably means linear 5× = log2FC of 2.32. "log2FC of 5" means 32× linear. Always say which.
- **Different threshold for up vs down.** Sometimes biology asks for this (e.g., a tumor suppressor screen). State it explicitly if you do it.
- **Threshold tuned post-hoc to get a "nicer" number.** Pick the threshold from study type or pre-registered analysis plan, not from the resulting gene-count.

## Cheat sheet

| If your study is... | Use |log2FC| ≥ | Notes |
|---------------------|-----------------|-------|
| Cell-line KO/KD | 1-2 | Big, clean effects expected |
| Cell-line drug | 1 | Standard |
| Primary tissue, treated | 0.5-1 | Heterogeneity dilution |
| In-vivo disease cohort | 0.5 | High inter-subject variance |
| Time course (early) | 0.3-0.5 | Cascade still building |
| Tumor vs normal | 1 | Watch purity |
| GSEA ranked input | none | Full list |
