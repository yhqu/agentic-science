# ORA vs GSEA — Choose the Right Method

The single most common error in pathway-enrichment analysis is submitting the wrong input to the wrong method. This document walks through the choice with worked examples.

---

## Side-by-side

| | ORA | GSEA |
|---|---|---|
| Input | Discrete gene list (e.g., DEGs) | Ranked list of *all* genes |
| Underlying test | Hypergeometric (Fisher's exact) | Kolmogorov-Smirnov-like running statistic |
| Direction handling | Run up- and down-regulated separately | Built-in via signed NES |
| Threshold dependency | Sensitive to your DE significance cutoff | Cutoff-free |
| Tools | clusterProfiler `enrichKEGG`/`enrichGO`/`enrichPathway`; gseapy `enrichr`; EnrichR | clusterProfiler `gseKEGG`/`gseGO`; gseapy `prerank`/`gsea`; fgsea |
| Speed | Seconds | Minutes (permutation null) |
| Best when | Strong DE signal, clear cutoff | Subtle coordinated changes |
| Output emphasis | "Which pathways are over-represented in the hit list?" | "Are pathway members concentrated at the top of the ranking?" |

---

## When ORA wins

- You have a small, high-confidence DE list (say, 100–500 genes at FDR < 0.05).
- You want a quick, intuitive answer: "what pathways are over-represented in these genes vs the background?"
- The DE signal is strong and well-separated from noise.
- You're cross-tabulating multiple conditions and need consistent gene-list inputs.

ORA limitation: it ignores the magnitude of effect. A gene at FDR 0.04 and FDR 0.0001 are equal members of the input list.

---

## When GSEA wins

- The DE signal is subtle — many small changes in the same direction.
- A cutoff would discard biology (e.g., only a handful of genes at FDR < 0.05, but a clear shift in the ranking).
- You want to detect coordinated changes that don't pass per-gene significance.
- You want a method that doesn't depend on the DE cutoff you chose.

GSEA limitation: requires the full ranked list (often the original DE results, not a filtered list), and is slower.

---

## Worked example 1 — ORA done right

DE results: 312 genes at FDR < 0.05, 200 up and 112 down.

```r
library(clusterProfiler)
library(org.Hs.eg.db)

up   <- bitr(de_up_symbols,   fromType = "SYMBOL", toType = "ENTREZID",
             OrgDb = org.Hs.eg.db)$ENTREZID
down <- bitr(de_down_symbols, fromType = "SYMBOL", toType = "ENTREZID",
             OrgDb = org.Hs.eg.db)$ENTREZID
universe <- bitr(rownames(deseq_results), fromType = "SYMBOL", toType = "ENTREZID",
                 OrgDb = org.Hs.eg.db)$ENTREZID

ora_up   <- enrichKEGG(gene = up,   universe = universe, organism = "hsa",
                       pvalueCutoff = 0.05, pAdjustMethod = "BH")
ora_down <- enrichKEGG(gene = down, universe = universe, organism = "hsa",
                       pvalueCutoff = 0.05, pAdjustMethod = "BH")
```

Key points:
- Up and down were separated.
- Universe was set to the tested gene set, not all annotated genes.
- BH-FDR applied.

---

## Worked example 2 — GSEA done right

Input: all 18 000 tested genes with log2FC.

```r
library(clusterProfiler)
ranked <- deseq_results$log2FoldChange
names(ranked) <- deseq_results$entrez_id
ranked <- sort(ranked, decreasing = TRUE)

gsea <- gseKEGG(geneList = ranked, organism = "hsa",
                minGSSize = 15, maxGSSize = 500,
                pvalueCutoff = 0.05, pAdjustMethod = "BH",
                seed = TRUE)
```

```python
import gseapy as gp
ranked = de_df.set_index("entrez_id")["log2FoldChange"].sort_values(ascending=False)
res = gp.prerank(rnk=ranked, gene_sets="KEGG_2021_Human",
                 outdir="gsea_out", min_size=15, max_size=500, seed=42)
```

Key points:
- All genes included, sorted descending by log2FC.
- Signed ranking handles direction automatically.
- Min/max set sizes filter very small or very generic pathways.
- Random seed set for reproducibility.

---

## The signed-ranking question for GSEA

What statistic to use for the ranking?

| Statistic | Pros | Cons |
|---|---|---|
| log2 fold-change | Direct, interpretable | Noisy for low-expression genes |
| signed -log10(p) × sign(log2FC) | Combines size and significance | Sensitive to p-value calibration |
| Wald statistic (DESeq2) | Native model output, accounts for variance | Less portable across tools |
| `apeglm`-shrunken log2FC | Reduced noise for small effects | Adds a shrinkage step |

For most use cases: signed -log10(p) × sign(log2FC), or `apeglm`-shrunken log2FC. Don't use absolute log2FC unless you genuinely don't care about direction.

---

## Common up/down mistakes

### Mistake 1 — Pooling for ORA

Submitting all DEGs to a single ORA run pools opposing directions. A pathway can appear "enriched" because it has 5 up and 5 down genes — but biologically that's saying nothing coherent.

Fix: run up and down separately. Combine significant pathways post-correction: `enriched_pathways = up ∪ down`.

### Mistake 2 — Unsigned ranking for GSEA

Using `abs(log2FC)` for the ranking treats up and down equally and produces NES values that don't distinguish direction. You lose the most informative output of GSEA.

Fix: use a signed score.

### Mistake 3 — Single tail of the ranking

GSEA with `permutation_type = "phenotype"` requires raw expression data, not a pre-ranked list. `prerank` mode uses a pre-ranked statistic and is the typical choice when DE has already been done.

Fix: use `prerank` (gseapy) or `gseKEGG`/`gseGO` (clusterProfiler).

---

## "Pathway X is enriched but I expected Y" — debug checklist

1. Was the right method used (ORA for list, GSEA for ranking)?
2. Was the identifier type consistent across input, universe, and gene-set DB?
3. Was the universe set explicitly for ORA?
4. Were up- and down-regulated genes separated?
5. Was the ranking signed for GSEA?
6. Is the expected pathway in the chosen gene-set collection? (Reactome is more detailed than KEGG; Hallmark omits many specific pathways.)
7. Did the expected pathway pass the min/max size filter?

---

## Combining results across collections

It's reasonable to run multiple gene-set sources and report concordance, e.g., "the IFN-gamma response is enriched in Hallmark, KEGG, and Reactome." But the correction across collections is non-trivial:

- Within-collection FDR is what each tool reports.
- Cross-collection FDR would require pooling all tests across collections — usually not done; the redundancy makes pooled correction over-conservative.

The pragmatic approach: report per-collection enrichment with within-collection FDR, and discuss concordance qualitatively.

---

## References

- Subramanian A et al. *Gene set enrichment analysis.* PNAS 2005;102:15545–15550.
- Khatri P, Sirota M, Butte AJ. *Ten years of pathway analysis.* PLoS Comp Biol 2012;8:e1002375.
- Maleki F et al. *Gene set analysis: challenges, opportunities, and future research.* Front Genet 2020;11:654.
