# WGCNA Troubleshooting

Failure modes and how to escape them.

---

## Installation

### `package 'WGCNA' is not available`

WGCNA is on Bioconductor, not CRAN.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("WGCNA")
```

### CRAN mirror not set

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
```

### Cannot install svglite

PNG is always produced as a fallback. Install only if you actually need vector output:

```r
install.packages("svglite")
```

---

## Data Preparation

### Too few samples

WGCNA needs ≥15 samples to produce stable modules. Below that, correlations are too noisy.

Options:
- Pool replicates if biologically meaningful
- Use a different method: direct-correlation networks, signature analysis
- Combine across datasets if the design supports it

### Excessive missing values

```r
sum(is.na(datExpr)) / prod(dim(datExpr))
# > drop genes / samples with too many NAs
gene_na <- colMeans(is.na(datExpr))
datExpr <- datExpr[, gene_na < 0.10]
# or impute
library(impute); datExpr <- impute.knn(as.matrix(datExpr))$data
```

### Sample / metadata names don't match

```r
common <- intersect(rownames(datExpr), rownames(meta))
stopifnot(length(common) >= 15)
datExpr <- datExpr[common, ]
meta    <- meta[common, ]
```

---

## Soft-Power Selection

### No power reaches R² ≥ 0.85

Causes and fixes:

1. **Batch effects** — diagnose with PCA, correct with ComBat or `limma::removeBatchEffect()`
2. **Wrong network type** — try `networkType="unsigned"` or `"signed hybrid"` and compare R²
3. **Too many low-variance genes** — tighten the filter to top 3000 by CV
4. **Heterogeneous samples** — split by cell type / tissue and analyze separately, or switch to `corType="bicor"`

If the highest R² achievable is still 0.70–0.85, you can proceed but document the limitation. Below 0.70, WGCNA is the wrong tool.

### Recommended power > 20

Same root causes as above. Forcing a high power tightens the network artificially; the underlying data is just not scale-free.

---

## Network Construction

### System is computationally singular

Duplicate or constant-variance genes:

```r
zero_var <- apply(datExpr, 2, var) == 0
datExpr  <- datExpr[, !zero_var]
# duplicates
datExpr  <- datExpr[, !duplicated(t(datExpr))]
```

### All genes in grey module

The `minModuleSize` is too large, or the network is too sparse.

```r
net <- blockwiseModules(datExpr, power = soft_power,
                        minModuleSize = 20,   # was 30
                        mergeCutHeight = 0.25,
                        verbose = 3)
```

If still all grey, increase top-N (5,000 → 10,000) or revisit the gene filter.

### Many tiny modules

Opposite problem. Push merging harder and require larger modules.

```r
net <- blockwiseModules(datExpr, power = soft_power,
                        minModuleSize = 50,
                        mergeCutHeight = 0.15,
                        verbose = 3)
```

### Memory error

For large gene sets, blockwise processing helps:

```r
net <- blockwiseModules(datExpr, power = soft_power,
                        maxBlockSize = 5000,  # process 5k genes per block
                        verbose = 3)
```

Or just reduce top-N. WGCNA scales with `gene²`.

---

## Module-Trait Correlation

### No significant correlations

Most common cause: traits encoded as factors / characters. WGCNA's `cor()` will silently coerce them to something useless.

```r
sapply(traits, class)
# every column must be numeric
traits[] <- lapply(traits, function(x) {
  if (is.factor(x) || is.character(x)) as.numeric(as.factor(x)) else as.numeric(x)
})
```

Other causes:
- Sample size too small (need ≥20 for stable correlations)
- Trait has no variation in the cohort
- Traits not biologically associated with co-expression structure

### Incompatible dimensions

Sample order mismatch.

```r
common <- intersect(rownames(MEs), rownames(traits))
MEs    <- MEs[common, ]
traits <- traits[common, ]
```

---

## Hub Genes

### `subscript out of bounds` in connectivity

Module-color vector length doesn't match number of genes:

```r
stopifnot(length(moduleColors) == ncol(datExpr))
names(moduleColors) <- colnames(datExpr)
```

### Top hubs have unexpectedly low kWithin

Power was probably too high, sparsifying the network too aggressively. Re-check `pickSoftThreshold` output and recompute the network at the smallest power that gives R² ≥ 0.85.

---

## Enrichment

### `No gene can be mapped`

Gene-ID format mismatch — likely ENSEMBL IDs vs HGNC symbols.

```r
library(clusterProfiler); library(org.Hs.eg.db)
ez <- bitr(mod_genes, fromType = "ENSEMBL", toType = "SYMBOL",
           OrgDb = org.Hs.eg.db)
mod_genes_symbol <- ez$SYMBOL
```

### Wrong organism

```r
BiocManager::install("org.Hs.eg.db")   # human
BiocManager::install("org.Mm.eg.db")   # mouse
BiocManager::install("org.Rn.eg.db")   # rat
```

### No terms returned

- Module too small (<30 genes): pool with related modules or relax thresholds
- Gene symbols inconsistent with the annotation DB version
- Try a different ontology: BP, MF, CC, or KEGG instead of GO

---

## Visualization

### `cannot open graphics device`

```r
graphics.off()
```

Make sure you opened only one device with `png()` / `svg()` / `dev.off()` discipline.

### Heatmap labels overlap

```r
Heatmap(data,
        row_names_gp    = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 6),
        show_row_names  = FALSE)
```

### Plot too small / cut off

```r
png("plot.png", width = 1500, height = 900, res = 150)
par(mar = c(8, 8, 4, 4))
# ... plot ...
dev.off()
```

---

## Performance

### Analysis takes hours

1. Reduce top-N to 5,000–8,000 (network construction is O(n²))
2. Enable threading: `enableWGCNAThreads(nThreads = 4)` (outside RStudio; in RStudio use `allowWGCNAThreads()`)
3. Use blockwise: `maxBlockSize = 5000`

### Session crashes

Insufficient RAM. Reduce gene count, close other applications, or move to a larger machine. WGCNA's memory footprint scales with the square of the gene count.

---

## Interpretation

### Grey module meaning

The "junk drawer" — genes that didn't fit any module. Expect 10–30% of genes here. Exclude from biological interpretation; it is not a module.

### How many modules should I expect?

5–25 is typical for 5,000–10,000 genes. Much fewer (1–3) usually indicates over-merging; many more (50+) indicates under-merging or excessive granularity.

### Module colors changed between runs

Colors are assigned alphabetically by module size and can shuffle when sizes change slightly. Track modules by their gene composition or eigengene values, not by color.

---

## When To Stop

Stop and reconsider WGCNA when:

- Highest scale-free R² across all reasonable powers stays below 0.70
- More than half of genes land in grey under reasonable parameter settings
- All modules correlate equally with all traits (no specific signal)
- The recommended power exceeds 20

In those cases, the data may be too noisy, batch-confounded, or non-modular for WGCNA. Direct correlation networks, sparse PCA, or single-gene differential expression may be more honest tools.

---

## Resources

- WGCNA FAQ: https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/faq.html
- WGCNA tutorials: https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/Tutorials/
- Bioconductor support: https://support.bioconductor.org/t/wgcna/
- `best_practices.md` and `parameter_tuning.md` in this skill
