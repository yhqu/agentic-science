# Result-Table Column Names Across DE Tools

The three common tools — DESeq2, edgeR, limma — produce results tables with similar information under different column names. When the agent inherits a table from a colleague's analysis, the first thing to do is identify which tool produced it.

## DESeq2

```r
res <- DESeq2::results(dds)
colnames(res)
# "baseMean" "log2FoldChange" "lfcSE" "stat" "pvalue" "padj"
```

| Column | What it is |
|--------|-----------|
| `baseMean` | Average normalized expression across all samples |
| `log2FoldChange` | Wald estimate of the log₂ fold change |
| `lfcSE` | Standard error of the LFC estimate |
| `stat` | Wald statistic (`log2FoldChange / lfcSE`) |
| `pvalue` | Raw two-sided p-value from the Wald test |
| `padj` | Benjamini-Hochberg-adjusted p-value (the one to filter on) |

After `lfcShrink()`, the `log2FoldChange` column is replaced with shrunken values; `pvalue` and `padj` remain unchanged.

## edgeR

```r
tt <- edgeR::topTags(qlf, n = Inf)$table
colnames(tt)
# "logFC" "logCPM" "F" "PValue" "FDR"
```

| Column | What it is |
|--------|-----------|
| `logFC` | log₂ fold change (MLE) |
| `logCPM` | log₂ counts-per-million (analogous to baseMean) |
| `F` or `LR` | Quasi-likelihood F-statistic or likelihood ratio statistic, depending on test |
| `PValue` | Raw p-value |
| `FDR` | Benjamini-Hochberg-adjusted p-value (filter on this) |

## limma / limma-voom

```r
tt <- limma::topTable(fit, coef = "condition", number = Inf)
colnames(tt)
# "logFC" "AveExpr" "t" "P.Value" "adj.P.Val" "B"
```

| Column | What it is |
|--------|-----------|
| `logFC` | Moderated log₂ fold change estimate |
| `AveExpr` | Average expression (log-CPM after voom transformation) |
| `t` | Moderated t-statistic |
| `P.Value` | Raw p-value |
| `adj.P.Val` | Benjamini-Hochberg-adjusted p-value (filter on this) |
| `B` | Log-odds of differential expression (rarely used) |

## Cross-tool mapping

| Concept | DESeq2 | edgeR | limma |
|---------|--------|-------|-------|
| Effect size (log2 fold change) | `log2FoldChange` | `logFC` | `logFC` |
| Mean expression metric | `baseMean` (normalized counts) | `logCPM` | `AveExpr` |
| Test statistic | `stat` (Wald) | `F` or `LR` | `t` (moderated) |
| Raw p-value | `pvalue` | `PValue` | `P.Value` |
| Adjusted p-value (filter on) | `padj` | `FDR` | `adj.P.Val` |
| Standard error of LFC | `lfcSE` | not directly; back out from logFC and test stat | inferable from `s2.post` |

## Idioms for the standard significance filter

DESeq2:
```r
sig <- subset(res, padj <= 0.05 & abs(log2FoldChange) >= 1)
```

edgeR:
```r
sig <- subset(tt, FDR <= 0.05 & abs(logFC) >= 1)
```

limma:
```r
sig <- subset(tt, adj.P.Val <= 0.05 & abs(logFC) >= 1)
```

## Translating between conventions

When merging results from multiple tools (rare but happens in benchmarks), standardize to a common schema before joining:

```r
deseq_std <- data.frame(
  gene_id = rownames(deseq_res),
  log2FC  = deseq_res$log2FoldChange,
  pvalue  = deseq_res$pvalue,
  padj    = deseq_res$padj
)
edger_std <- data.frame(
  gene_id = rownames(edger_tt),
  log2FC  = edger_tt$logFC,
  pvalue  = edger_tt$PValue,
  padj    = edger_tt$FDR
)
limma_std <- data.frame(
  gene_id = rownames(limma_tt),
  log2FC  = limma_tt$logFC,
  pvalue  = limma_tt$P.Value,
  padj    = limma_tt$adj.P.Val
)
```

Now they're comparable. Don't compare magnitudes blindly — the LFCs from each tool reflect different models (see [interpretation_pitfalls.md#12](interpretation_pitfalls.md)).

## What about other tools

- **NOISeq, DEGseq, sleuth**: similar idea, different column names. Check the documentation; the same logic applies — find the FDR-adjusted column.
- **Salmon's "differential expression mode"**: rare; if used, the output is typically passed into one of the three tools above via tximport.
- **Old microarray analyses (limma on Affymetrix)**: identical columns to limma-voom (`adj.P.Val` etc.).
