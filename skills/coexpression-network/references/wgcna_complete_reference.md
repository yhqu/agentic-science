# WGCNA Complete Reference

Stand-alone R code for every step of the WGCNA workflow. Use this when sourcing
the helpers in `scripts/` is inconvenient (e.g. interactive notebook, custom
subprocess constraints), or when you want to understand exactly what each helper
does under the hood.

---

## 1. Data Preparation

```r
library(WGCNA)
allowWGCNAThreads()
options(stringsAsFactors = FALSE)

expr <- read.csv("normalized_expression.csv", row.names = 1)  # genes × samples
meta <- read.csv("sample_metadata.csv",       row.names = 1)

# Orient: samples × genes
datExpr0 <- as.data.frame(t(expr))

# Drop bad rows / columns
gsg <- goodSamplesGenes(datExpr0, verbose = 3)
if (!gsg$allOK) {
  cat("dropped ", sum(!gsg$goodGenes), " genes and ",
      sum(!gsg$goodSamples), " samples\n", sep = "")
  datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes]
}

# Top-variable subset
cv <- apply(datExpr0, 2, function(x) sd(x) / mean(x))
top_n <- 5000
top  <- names(sort(cv, decreasing = TRUE))[seq_len(top_n)]
datExpr <- datExpr0[, top]
cat("retained ", ncol(datExpr), " genes\n")

# Outlier sample check
sampleTree <- hclust(dist(datExpr), method = "average")
plot(sampleTree, main = "Sample dendrogram", sub = "", xlab = "")
```

If a few samples sit far above the rest of the tree, consider removing them:

```r
keep <- cutreeStatic(sampleTree, cutHeight = 15000, minSize = 10) == 1
datExpr <- datExpr[keep, ]
meta    <- meta[keep, ]
```

---

## 2. Soft-Power Selection

```r
powers <- 1:20
sft <- pickSoftThreshold(datExpr, powerVector = powers,
                         networkType = "signed", verbose = 5)

par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1],
     -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     type = "n", xlab = "soft threshold (power)",
     ylab = "signed R² (scale-free fit)",
     main = "Scale-free topology fit")
text(sft$fitIndices[, 1],
     -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, col = "red", cex = 0.9)
abline(h = 0.85, col = "blue", lty = 2)

plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     type = "n", xlab = "soft threshold (power)",
     ylab = "mean connectivity",
     main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5],
     labels = powers, col = "red", cex = 0.9)

# Pick the smallest power with R² ≥ 0.85, or fall back to max R²
soft_power <- min(sft$fitIndices$Power[sft$fitIndices$SFT.R.sq > 0.85])
if (is.infinite(soft_power)) {
  soft_power <- sft$fitIndices$Power[which.max(sft$fitIndices$SFT.R.sq)]
  cat("no power reached R²≥0.85; using ", soft_power,
      " (R²=", max(sft$fitIndices$SFT.R.sq), ")\n", sep = "")
} else {
  cat("selected power=", soft_power, "\n", sep = "")
}
```

---

## 3. Network Construction (one-step)

```r
net <- blockwiseModules(
  datExpr,
  power            = soft_power,
  TOMType          = "signed",
  networkType      = "signed",
  minModuleSize    = 30,
  reassignThreshold = 0,
  mergeCutHeight   = 0.25,
  numericLabels    = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs         = FALSE,   # TRUE if you need the TOM later
  verbose          = 3
)

moduleColors <- labels2colors(net$colors)
table(moduleColors)
```

Two-step alternative (advanced — gives full control over the dendrogram):

```r
adj  <- adjacency(datExpr, power = soft_power, type = "signed")
TOM  <- TOMsimilarity(adj, TOMType = "signed")
diss <- 1 - TOM
tree <- hclust(as.dist(diss), method = "average")

dynMods <- cutreeDynamic(dendro = tree, distM = diss,
                         deepSplit = 2, pamRespectsDendro = FALSE,
                         minClusterSize = 30)
dynCols <- labels2colors(dynMods)

# Merge similar modules
MEs   <- moduleEigengenes(datExpr, dynCols)$eigengenes
diff  <- 1 - cor(MEs)
mTree <- hclust(as.dist(diff), method = "average")
merged <- mergeCloseModules(datExpr, dynCols, cutHeight = 0.25)
moduleColors <- merged$colors
```

---

## 4. Module-Trait Correlation

```r
MEs <- moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs <- orderMEs(MEs)

# Encode traits as numeric
traits <- meta[, c("weight_g", "glucose_mg_dl"), drop = FALSE]
traits[] <- lapply(traits, function(x) {
  if (is.factor(x) || is.character(x)) as.numeric(as.factor(x)) else as.numeric(x)
})

cor_mat  <- cor(MEs, traits, use = "p")
pval_mat <- corPvalueStudent(cor_mat, nrow(datExpr))

# Annotated heatmap (ComplexHeatmap)
library(ComplexHeatmap); library(circlize)
text_mat <- matrix(
  paste0(signif(cor_mat, 2), "\n(", signif(pval_mat, 1), ")"),
  nrow = nrow(cor_mat)
)
Heatmap(
  cor_mat,
  name = "cor",
  col = colorRamp2(c(-1, 0, 1), c("steelblue", "white", "firebrick")),
  cluster_rows = FALSE, cluster_columns = FALSE,
  cell_fun = function(j, i, x, y, w, h, fill) {
    grid.text(text_mat[i, j], x, y, gp = gpar(fontsize = 8))
  },
  row_names_side = "left",
  column_title = "Module-Trait Relationships"
)
```

---

## 5. Hub Genes

```r
# Intramodular connectivity
adj <- adjacency(datExpr, power = soft_power, type = "signed")
deg <- intramodularConnectivity(adj, moduleColors)

# Module membership: cor(gene, ME)
MM  <- as.data.frame(cor(datExpr, MEs, use = "p"))
MMp <- as.data.frame(corPvalueStudent(as.matrix(MM), nrow(datExpr)))

# Per-module top-N by kWithin
hub_list <- lapply(setdiff(unique(moduleColors), "grey"), function(mod) {
  in_mod <- moduleColors == mod
  genes  <- colnames(datExpr)[in_mod]
  data.frame(
    gene    = genes,
    module  = mod,
    kWithin = deg$kWithin[in_mod],
    MM      = abs(MM[in_mod, paste0("ME", mod)]),
    hub_score = abs(MM[in_mod, paste0("ME", mod)]) * deg$kWithin[in_mod]
  )
})
hubs <- do.call(rbind, hub_list)
hubs <- hubs[order(hubs$module, -hubs$hub_score), ]
head(hubs, 50)
```

---

## 6. Functional Enrichment (clusterProfiler)

```r
library(clusterProfiler)
library(org.Hs.eg.db)  # swap for org.Mm.eg.db (mouse), org.Rn.eg.db (rat)

mod <- "turquoise"
mod_genes <- colnames(datExpr)[moduleColors == mod]

ego <- enrichGO(
  gene          = mod_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.10,
  readable      = TRUE
)
head(ego@result, 10)
dotplot(ego, showCategory = 20)

# KEGG (needs Entrez IDs)
ez <- bitr(mod_genes, fromType = "SYMBOL", toType = "ENTREZID",
           OrgDb = org.Hs.eg.db)
kk <- enrichKEGG(gene = ez$ENTREZID, organism = "hsa",
                 pvalueCutoff = 0.05, qvalueCutoff = 0.10)
head(kk@result, 10)
```

---

## 7. Visualization

```r
# Module dendrogram with color band
plotDendroAndColors(
  net$dendrograms[[1]],
  labels2colors(net$colors)[net$blockGenes[[1]]],
  "Module",
  dendroLabels = FALSE, addGuide = TRUE, guideHang = 0.05,
  main = "Gene Dendrogram and Modules"
)

# Eigengene heatmap with sample annotation
library(ComplexHeatmap); library(circlize)
MEs_z <- t(scale(t(MEs)))
ha <- HeatmapAnnotation(
  Condition = meta$condition,
  col = list(Condition = c(control = "gray70", treated = "firebrick"))
)
Heatmap(
  MEs_z, name = "z(eigengene)",
  col = colorRamp2(c(-2, 0, 2), c("steelblue", "white", "firebrick")),
  top_annotation = ha,
  cluster_rows = TRUE, cluster_columns = TRUE,
  column_title = "Module Eigengene Expression"
)
```

---

## 8. Export

```r
gene_info <- data.frame(
  gene    = colnames(datExpr),
  module  = moduleColors,
  kWithin = deg$kWithin,
  kTotal  = deg$kTotal,
  stringsAsFactors = FALSE
)
write.csv(gene_info, "wgcna_gene_modules.csv", row.names = FALSE)
write.csv(cor_mat,  "wgcna_module_trait_cor.csv")
saveRDS(net,        "wgcna_network.rds")
saveRDS(moduleColors, "wgcna_module_colors.rds")
saveRDS(datExpr,    "wgcna_expression_matrix.rds")
cat("WGCNA pipeline complete\n")
```

---

## End-to-End Example

```r
library(WGCNA); allowWGCNAThreads()

# Load + filter
expr    <- read.csv("expr.csv", row.names = 1)
meta    <- read.csv("meta.csv", row.names = 1)
datExpr0 <- as.data.frame(t(expr))
gsg     <- goodSamplesGenes(datExpr0, verbose = 0)
datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes]
cv      <- apply(datExpr0, 2, function(x) sd(x) / mean(x))
datExpr <- datExpr0[, names(sort(cv, decreasing = TRUE))[1:5000]]

# Power
sft         <- pickSoftThreshold(datExpr, powerVector = 1:20, networkType = "signed", verbose = 0)
soft_power  <- min(sft$fitIndices$Power[sft$fitIndices$SFT.R.sq > 0.85])
if (is.infinite(soft_power)) soft_power <- sft$fitIndices$Power[which.max(sft$fitIndices$SFT.R.sq)]

# Network
net <- blockwiseModules(
  datExpr, power = soft_power, TOMType = "signed", networkType = "signed",
  minModuleSize = 30, mergeCutHeight = 0.25, numericLabels = TRUE, verbose = 0
)
moduleColors <- labels2colors(net$colors)

# Module-trait
MEs    <- orderMEs(moduleEigengenes(datExpr, moduleColors)$eigengenes)
traits <- meta[, sapply(meta, is.numeric)]
cor_mat <- cor(MEs, traits, use = "p")

# Hubs
adj <- adjacency(datExpr, power = soft_power, type = "signed")
deg <- intramodularConnectivity(adj, moduleColors)

# Export
write.csv(data.frame(gene = colnames(datExpr), module = moduleColors, deg),
          "gene_modules.csv", row.names = FALSE)
write.csv(cor_mat, "module_trait_cor.csv")
cat("done\n")
```
