# WGCNA Best Practices

How to prepare data, set sample-size expectations, filter genes, pick parameters, and interpret modules without over-claiming.

---

## Data Preparation

### Acceptable inputs

| Source | Acceptable |
|---|---|
| VST counts from DESeq2 | Yes — recommended for n ≥ 30 |
| rlog counts from DESeq2 | Yes — recommended for n < 30 |
| log2(TPM+1) | Yes |
| log2(FPKM+1) | Yes (legacy data; TPM preferred) |
| log2(counts+1) | OK but not ideal — VST/rlog are better |
| Raw counts | **No** — normalize first |
| Data with uncorrected batch effects | **No** — correct first |

### Matrix orientation

A typical pipeline emits genes × samples. WGCNA wants the transpose: samples × genes.

```r
expr_matrix <- read.csv("expression.csv", row.names = 1)
# rows = genes, cols = samples
datExpr <- t(expr_matrix)
# rows = samples, cols = genes
```

Get this wrong and every downstream call silently produces garbage — eigengenes computed across genes instead of samples, correlations pointing the wrong dimension. The loader script does it for you; verify by `dim(datExpr)`.

### Sample QC

Always run `goodSamplesGenes()` first. It catches genes with too many zeros and samples that look broken:

```r
gsg <- goodSamplesGenes(datExpr, verbose = 3)
if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
```

Then visually inspect with a sample dendrogram. Outliers usually mean failed sequencing or a wildly different biological state. Cut them out only if you can justify it; document the removal.

---

## Sample Size

| n | Verdict |
|---|---|
| <15 | Not appropriate. Correlations are too noisy; modules will be unreliable. Use direct-correlation networks or signature analysis instead. |
| 15–30 | Minimum. Use conservative settings (smaller top-N, larger minModuleSize). Validate with a held-out cohort if possible. |
| 30–50 | Comfortable. Defaults work well. |
| 50+ | Generous. You can use 10k+ genes and detect finer modules. |

A useful rule of thumb: aim for at least 20 samples per 1,000 genes you include in the network.

---

## Gene Filtering

### How many genes?

| Sample size | Top-N range |
|---|---|
| <30 | 3,000–5,000 |
| 30–50 | 5,000–10,000 |
| >50 | 10,000–15,000 |

### How to filter

Variance- or CV-based selection is the standard. Low-variance genes don't contribute information.

```r
gene_var <- apply(datExpr, 2, var)
top_genes <- names(sort(gene_var, decreasing = TRUE))[seq_len(top_n)]
datExpr <- datExpr[, top_genes]
```

Alternative: filter by mean expression threshold first to drop noise floor, then by variance.

Do not filter by trait-association significance before WGCNA — that biases the network toward genes already known to correlate with the trait and is statistically circular.

---

## Soft-Thresholding Power

WGCNA raises gene-gene correlations to a power to enforce scale-free topology — most genes have few connections, a few are heavily connected (hubs), mimicking the topology of real biological networks.

### Selection rule

Choose the smallest power where the scale-free fit R² ≥ 0.85. If no power reaches 0.85, use the maximum-R² power and document the limitation.

| Data type | Typical range |
|---|---|
| RNA-seq | 6–12 |
| Microarray | 4–10 |
| High-noise | 12–20 |

If recommended power > 20, something is wrong: investigate batch effects, normalization, or whether the data is suitable at all.

---

## Module Detection

Three key parameters interact:

### `minModuleSize`

Smallest allowed module. Default 30.

- 20–25: more, smaller modules — good when the gene set is focused or you want to capture small pathways
- 30 default
- 50–100: broad themes; useful for large networks

### `deepSplit` (0–4)

How aggressively to split modules.

- 0–1: large, broad modules
- 2 default
- 3–4: fine-grained splitting; many small modules

### `mergeCutHeight` (0–1)

Modules with eigengene correlation > (1 - mergeCutHeight) get merged.

- 0.15: merge modules with correlation > 0.85 — aggressive
- 0.25 default — merge correlation > 0.75
- 0.35: conservative; preserve subtly different modules

Interaction: `minModuleSize=50, deepSplit=1, mergeCutHeight=0.15` produces few large modules; `minModuleSize=20, deepSplit=3, mergeCutHeight=0.35` produces many small ones.

---

## Module-Trait Correlation

### Encoding traits

```r
traits <- data.frame(
  age      = as.numeric(meta$age),                       # continuous
  treated  = as.numeric(meta$treatment == "treated"),    # binary 0/1
  # multi-level: one-hot
  model.matrix(~ tumor_stage - 1, data = meta)
)
```

Never feed character / factor columns directly — `cor()` will silently produce nonsense.

### Interpreting

| |r| | Verdict |
|---|---|
| >0.7 | Strong |
| 0.5–0.7 | Moderate |
| 0.3–0.5 | Weak — interpret cautiously |
| <0.3 | No useful association regardless of p-value |

At large n, p-values get small for trivial effect sizes. Always combine p-values with effect-size thresholds.

### Adjust for multiple testing

Adjust across modules × traits with Benjamini-Hochberg:

```r
p_adj <- matrix(p.adjust(c(module_trait_pval), method = "BH"),
                nrow = nrow(module_trait_pval))
```

Treat each module × trait combination as one test.

---

## Hub-Gene Identification

Three complementary metrics:

### Intramodular connectivity (`kWithin`)

Sum of adjacencies within the module. High `kWithin` = central to the module.

### Module membership (`MM`)

Correlation between a gene's expression and the module eigengene. `MM ≈ 1` means the gene's expression is essentially the module signature.

### Gene significance (`GS`)

Correlation between gene expression and a trait. High `GS` = strongly trait-associated.

### Combined hub score

`MM × kWithin` (or `MM^2`) captures "central to the module AND its expression really is the module signature." Genes with high `MM` and high `GS` simultaneously are the **trait-associated hubs** worth experimental follow-up.

---

## Quality-Control Checkpoints

Before publishing or carrying results forward:

1. **Sample dendrogram** — no obvious outliers
2. **Scale-free R²** — ≥0.85 ideal, ≥0.75 acceptable with caveats, <0.75 means stop and re-investigate
3. **Module sizes** — typically 5–30 modules; grey module ≤30% of genes
4. **Module-trait pattern** — at least some modules correlate with at least some traits, and the pattern makes biological sense
5. **Hub-gene plausibility** — top hubs include known regulators (TFs, kinases) of relevant pathways

A bad WGCNA can fail any of these; do not skip the inspection.

---

## Common Pitfalls

1. **Raw counts as input** — violates assumptions; always normalize
2. **Uncorrected batch effects** — modules will reflect batch, not biology
3. **Sample size too small** — unstable correlations; modules vary across reruns
4. **Too many genes** — computational cost and noise; stick to top-variable
5. **Ignoring grey module** — fine, but ignore it in *interpretation*, not in QC
6. **Over-claiming small modules** — modules with <20 genes are usually noise
7. **Treating module colors as identifiers** — they are assigned alphabetically by size and can flip between runs; track by composition or eigengene
8. **Sign-confusion on signed vs unsigned networks** — signed networks only count positive correlations as connections; if you must include negative co-regulation, use signed hybrid

---

## Recommended Reading

- Langfelder & Horvath (2008) *BMC Bioinformatics* — the WGCNA paper
- Zhang & Horvath (2005) *Stat Appl Genet Mol Biol* — theoretical foundation
- Langfelder et al. (2011) *PLoS Comput Biol* — module preservation across datasets
