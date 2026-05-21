---
id: "skill_829b41ff6af64de7be92edfefce312cc"
name: "pathway-enrichment"
display-name: "Pathway Enrichment Analysis (ORA, GSEA, EnrichR)"
short-description: "Choose between Over-Representation Analysis (ORA), Gene Set Enrichment Analysis (GSEA), and EnrichR, and apply them correctly to KEGG, Reactome, GO, and MSigDB. Use when you have a gene list (ORA) or a ranked gene list (GSEA) and want to identify enriched pathways or gene sets."
category: "methodology"
keywords: "ORA, GSEA, EnrichR, hypergeometric, KEGG, Reactome, GO, MSigDB, clusterProfiler, gseapy, pathway, enrichment"
version: "1.0"
last-updated: "2026-05-20"
---

# Pathway Enrichment Analysis

Two questions, two methods, almost-but-not-quite-interchangeable. This skill helps you pick the right one and apply it correctly.

- You have a **discrete gene list** (e.g., DEGs at FDR < 0.05) and ask "which pathways are over-represented in this list?" — that's **Over-Representation Analysis (ORA)**.
- You have a **ranked list of all genes** (by log2 fold-change, signed -log10 p, or similar) and ask "are members of this pathway concentrated at the top or bottom of the ranking?" — that's **Gene Set Enrichment Analysis (GSEA)**.

Mixing them up is one of the most common silent errors in computational biology. If you submit a ranked list to an ORA tool (or vice versa), you'll get plausible-looking output that means something different from what you think.

This skill is distinct from [functional-enrichment-from-degs](../functional-enrichment-from-degs/SKILL.md), which orchestrates an end-to-end DEG → enrichment → reporting workflow. Use this skill when you want fine-grained control over method, gene set source, background, and direction handling.

---

## When to Use This Skill

✅ **Use when:**
- You have DEGs (or any defined gene list) and want to know which pathways are over-represented.
- You have a ranked list (full transcriptome ordered by some statistic) and want enrichment via GSEA.
- You need to compare enrichment results across conditions and want them computed consistently.
- You're choosing between MSigDB / KEGG / Reactome / GO gene sets for a specific question.
- You want to interpret an enrichment result and need help deciding what "domain-relevant" means.

❌ **Do not use when:**
- You haven't done DE yet — first use a DE skill (bulk-rnaseq-counts-to-de-deseq2, etc.).
- The downstream question is about transcription-factor binding — use chip-atlas or grn-pyscenic.
- You want network-based propagation rather than gene-set enrichment — use co-expression or GRN methods.

---

## Quick Start

ORA in R with clusterProfiler:

```r
library(clusterProfiler)
library(org.Hs.eg.db)

de_genes <- c("TP53", "BRCA1", "MYC", ...)
universe <- rownames(deseq_results)

ora_kegg <- enrichKEGG(gene = de_genes, organism = "hsa",
                       universe = universe, pvalueCutoff = 0.05)
```

GSEA in Python with gseapy:

```python
import gseapy as gp
ranked = de_df.set_index("gene")["log2FoldChange"].sort_values(ascending=False)
gsea_res = gp.prerank(rnk=ranked, gene_sets="KEGG_2021_Human",
                      outdir="gsea_out", seed=42)
```

Runtime: ORA is seconds; GSEA prerank is 1–5 minutes for ~20 K genes against a single library.

---

## Installation

### R

| Package | Version | License | Commercial use | Install |
|---|---|---|---|---|
| clusterProfiler | ≥ 4.10 | Artistic-2.0 | yes | `BiocManager::install("clusterProfiler")` |
| org.Hs.eg.db | ≥ 3.18 | Artistic-2.0 | yes | `BiocManager::install("org.Hs.eg.db")` |
| ReactomePA | ≥ 1.46 | GPL-2 | yes | `BiocManager::install("ReactomePA")` |
| msigdbr | ≥ 7.5 | MIT | yes | `install.packages("msigdbr")` |
| enrichplot | ≥ 1.22 | Artistic-2.0 | yes | `BiocManager::install("enrichplot")` |
| fgsea | ≥ 1.28 | MIT | yes | `BiocManager::install("fgsea")` |

### Python

| Package | Version | License | Commercial use | Install |
|---|---|---|---|---|
| gseapy | ≥ 1.1 | BSD-3 | yes | `pip install gseapy` |
| pandas | ≥ 2.0 | BSD-3 | yes | `pip install pandas` |
| matplotlib | ≥ 3.7 | PSF-2 | yes | `pip install matplotlib` |
| requests | ≥ 2.31 | Apache-2.0 | yes | `pip install requests` (for EnrichR REST) |

---

## Inputs

### For ORA

- **Required:** vector of gene identifiers (target list). Symbols, Entrez IDs, or Ensembl IDs (consistent type).
- **Strongly recommended:** the `universe` (background set — all genes that were tested, not just the DE ones). Defaults to all annotated genes if omitted, which over-counts.
- **Gene set source:** KEGG / Reactome / GO / MSigDB / custom GMT.

### For GSEA

- **Required:** ranked list of *all* genes with a continuous score. Common scores: log2FC, signed -log10(p), or a moderated t-statistic.
- **Gene set source:** same options as ORA.

### For comparison across conditions

A `data.frame` mapping `condition → gene list` (for ORA) or `condition → ranked list` (for GSEA).

---

## Outputs

| File | Description |
|---|---|
| `ora_results.csv` | One row per pathway: ID, description, p, p_adj, GeneRatio, BgRatio, gene list. |
| `gsea_results.csv` | One row per gene set: ES, NES, p_value, FDR, leading-edge genes. |
| `enrichment_dotplot.png/svg` | Top-N enriched pathways visualization. |
| `gsea_enrichment_plot_<set>.png` | Per-set GSEA running-enrichment plot. |
| `enrichment_object.rds` / `.pkl` | Full enrichResult / gseaResult object for downstream use. |

---

## Clarification Questions

### 1. ⚠️ CRITICAL: ASK THIS FIRST — Gene list or ranked list?

If you give the wrong answer, the rest of the analysis is wrong. Verify:

- "Genes that passed FDR < 0.05" → gene list → ORA.
- "All genes ranked by log2FC" → ranked list → GSEA.

If the user is unsure, look at the data they have. A two-column table of (gene, log2FC) for all genes points to GSEA; a one-column list of significant genes points to ORA.

### 2. Up- and down-regulated genes — separate or pooled?

For ORA:
- Run separate analyses for up-regulated and down-regulated genes.
- Pooling can hide direction-specific biology and produce misleading "balanced" pathways.

For GSEA:
- Use the full signed ranking (e.g., signed -log10(p) × sign(log2FC), or log2FC).
- Direction is built into the method via positive/negative NES.

### 3. Which gene set collection?

| Collection | Best for | Notes |
|---|---|---|
| MSigDB Hallmark (50 sets) | High-confidence summary | Curated; small and clean |
| KEGG pathways | Canonical signaling | Mid-size pathways |
| Reactome | Detailed mechanistic | More hierarchical; many smaller sets |
| GO Biological Process | Broad function | Many sets; redundancy |
| GO Molecular Function | Specific activities | Useful for protein-level inference |
| MSigDB C2/C5/C7 | Curated subsets | C7 = immune signatures; C2 = literature gene sets |
| Custom GMT | Project-specific | Provide the file |

Start with MSigDB Hallmark for high-level interpretation, then drill down with KEGG / Reactome if needed.

### 4. Background (universe) for ORA — what's tested vs all annotated?

The universe should be the genes that were *tested* in the DE analysis (i.e., passed the expression filter), not all annotated genes. Using "all annotated genes" inflates significance by including untested genes.

```r
universe <- rownames(deseq_results)  # genes that DESeq2 actually returned
ora <- enrichKEGG(gene = de_genes, universe = universe, ...)
```

### 5. Identifier type

Make the gene identifier type explicit at the call. Mismatches between symbol and Entrez are silent — they look like "no enrichment" when the real cause is failed lookup.

```r
de_entrez <- bitr(de_symbols, fromType = "SYMBOL", toType = "ENTREZID",
                  OrgDb = org.Hs.eg.db)
```

---

## Standard Workflow

### Step 1 — Identifier setup

Decide on the identifier type and convert if needed. Drop genes that fail to map (count and report).

### Step 2 — Run the chosen method

**ORA (clusterProfiler in R):**

```r
ora_kegg <- enrichKEGG(gene = de_genes_entrez,
                       organism = "hsa",
                       universe = universe_entrez,
                       keyType = "kegg",
                       pvalueCutoff = 0.05,
                       pAdjustMethod = "BH")
ora_go  <- enrichGO(gene = de_genes_entrez,
                    OrgDb = org.Hs.eg.db,
                    ont = "BP",
                    universe = universe_entrez,
                    pAdjustMethod = "BH",
                    pvalueCutoff = 0.05)
ora_reac <- ReactomePA::enrichPathway(gene = de_genes_entrez,
                                       universe = universe_entrez,
                                       pAdjustMethod = "BH",
                                       pvalueCutoff = 0.05)
```

**ORA (gseapy in Python via EnrichR):**

```python
import gseapy as gp
enr = gp.enrichr(gene_list=de_genes, gene_sets="KEGG_2021_Human",
                 background=universe, outdir="enrichr_out")
```

**GSEA (clusterProfiler):**

```r
gsea_kegg <- gseKEGG(geneList = ranked_geneList,    # named numeric vector, sorted descending
                     organism = "hsa",
                     pvalueCutoff = 0.05,
                     pAdjustMethod = "BH",
                     seed = TRUE)
```

**GSEA (gseapy prerank):**

```python
import gseapy as gp
res = gp.prerank(rnk=ranked_series, gene_sets="MSigDB_Hallmark_2020",
                 outdir="gsea_out", min_size=15, max_size=500, seed=42)
```

### Step 3 — Multiple-testing correction

All tools above apply BH-FDR by default. Verify in the output that the adjusted column is being used (`p.adjust`, `qvalue`, `padj`, `FDR` depending on tool).

### Step 4 — Interpret without keyword shopping

Never pre-filter pathways by keyword ("immune-related", "cancer-related"). Many biologically relevant pathways don't contain the obvious word in their name. Examine *all* significant pathways for biological relevance.

If a downstream question is "is there immune signal?", report enrichment results for all pathways, then discuss those that map to immune biology. Don't filter the input list to "immune-keyword pathways" — that's circular.

### Step 5 — Visualize

```r
library(enrichplot)
dotplot(ora_kegg, showCategory = 20)
gseaplot2(gsea_kegg, geneSetID = "hsa04110")
```

```python
gp.dotplot(enr.results, top_term=20)
```

### Step 6 — Save results

```r
saveRDS(ora_kegg, "ora_kegg.rds")
write.csv(as.data.frame(ora_kegg), "ora_kegg.csv", row.names = FALSE)
```

---

## When Scripts Fail

1. **Fix and retry (90%).** Often the identifier type is mismatched. Check `bitr()` conversion success rate.
2. **Modify the script (5%).** Tighten `minGSSize`/`maxGSSize` if too many tiny or too many gigantic pathways are dominating.
3. **Use as reference (4%).** Read the script, adapt for an unsupported organism or custom GMT.
4. **Write from scratch (1%).** Genuine novel organism with no annotation package.

---

## Decision Points

| Decision | Default | Override when |
|---|---|---|
| Method | ORA for gene list, GSEA for ranked list | Don't override |
| Gene set source | MSigDB Hallmark for high-level | KEGG/Reactome for mechanism; GO for breadth |
| Direction handling (ORA) | Separate up/down | Direction doesn't matter (e.g., variability signal) |
| Direction handling (GSEA) | Signed log2FC ranking | Unsigned -log10(p) for "any change" |
| Background (ORA) | Genes tested in DE | Whole transcriptome if no DE step |
| Adjusted p threshold | q < 0.05 | q < 0.10 for pilot/exploratory |
| Min/max gene set size | 15 / 500 | 10 / 1000 for very specific questions |
| Identifier type | Entrez | Symbol if tools accept and you trust the mapping |

---

## Common Issues

| Issue | Cause | Solution |
|---|---|---|
| ORA returns nothing | Background wasn't set; using whole genome inflates baseline | Set `universe` to the tested gene set |
| GSEA NES = NA for many sets | Min set size filter removed them | Lower `minGSSize` to 5 (with caveats); or accept they're too small |
| Identifier mismatch (low gene count in result) | Submitted Symbols to a tool expecting Entrez | `bitr()` to convert; check the lost-genes count |
| Pathway p < 1e-50 — too good to be true | Background mis-specified or duplicates | Verify universe; check for duplicated genes in the input list |
| Same pathway in KEGG vs Reactome vs GO | Pathway redundancy across databases | Normal; pick one collection for primary reporting |
| "No enrichment" despite obvious biology | Mixed identifier types between gene list and universe | Confirm both are the same type |
| GSEA running with no seed = irreproducible | Default seed varies | Set `seed = TRUE` (R) or `seed = 42` (Python) explicitly |
| Combined up+down gene list dilutes signal | Pooling balanced effects | Run separately; combine results after correction |
| Top pathways are extremely broad (e.g., "metabolism") | maxGSSize too high | Cap at 500; consider Hallmark or KEGG instead of full GO |
| KEGG download fails | KEGG REST API rate-limited or changed | Switch to MSigDB KEGG_LEGACY; retry later; use cached gene sets |
| Background includes untested low-expression genes | Used all annotated genes as universe | Use only genes that passed expression filtering in the DE step |
| EnrichR result fields look different across libraries | Each library has its own naming | Read column docs; common ones are "Term", "P-value", "Adjusted P-value", "Combined Score" |

---

## Best Practices

- **Pre-specify the method.** Decide ORA or GSEA based on input format, before seeing any result.
- **Always set the universe for ORA.** Whole-genome universes inflate every p-value.
- **Convert identifiers carefully.** Track conversion loss; if > 10% genes are dropped, investigate.
- **Run up- and down-regulated separately for ORA.** Combine after correction, not before.
- **Use GSEA with a signed ranking.** Direction matters; use log2FC or signed -log10(p).
- **Pin the gene-set version.** MSigDB releases are versioned (e.g., `v2024.1.Hs`). Record what you used.
- **Pin the random seed for GSEA.** Otherwise the permutation null is irreproducible.
- **Don't keyword-filter pathways before enrichment.** Pre-filtering by name is circular.
- **Interpret with restraint.** A pathway can be "significantly enriched" and still be a small piece of biology. Check leading-edge genes and effect sizes.
- **Cite the gene set source.** MSigDB requires registration; cite the relevant paper.

---

## Suggested Next Steps

After enrichment:

1. **functional-enrichment-from-degs** — for the orchestrated DEG → enrichment → report workflow.
2. **coexpression-network** — to ask whether the enriched pathway genes form a module in the expression data.
3. **upstream-regulator-analysis** — to identify TFs that may be driving the enriched pathways.
4. **grn-pyscenic** — for regulon-level inference complementing pathway-level views.
5. **literature-preclinical** — to check whether the enriched pathways have preclinical evidence in the disease.

---

## Related Skills

- **Companion:** [data-analysis-best-practices](../data-analysis-best-practices/SKILL.md) for the multiple-testing discipline.
- **Upstream:** any DE skill (RNA-seq, ATAC-seq, proteomics).
- **Wider workflow:** [functional-enrichment-from-degs](../functional-enrichment-from-degs/SKILL.md).

---

## References

**Bundled:**
- [references/ora_vs_gsea.md](references/ora_vs_gsea.md) — when to use which, with worked examples.
- [references/gene_set_databases.md](references/gene_set_databases.md) — KEGG, Reactome, GO, MSigDB compared.
- [references/identifier_mapping.md](references/identifier_mapping.md) — Symbol ↔ Entrez ↔ Ensembl pitfalls.

**Scripts:**
- `scripts/run_ora.R` — clusterProfiler-based ORA across multiple databases.
- `scripts/run_gsea.py` — gseapy prerank GSEA with multiple gene set libraries.
- `scripts/enrichr_query.py` — EnrichR REST API client with rate-limit handling.

**Primary citations:**
- Subramanian A et al. *Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles.* PNAS 2005;102:15545–15550.
- Yu G, Wang L-G, Han Y, He Q-Y. *clusterProfiler: an R package for comparing biological themes among gene clusters.* OMICS 2012;16:284–287.
- Wu T, Hu E, Xu S, et al. *clusterProfiler 4.0: a universal enrichment tool for interpreting omics data.* The Innovation 2021;2:100141.
- Chen EY et al. *Enrichr: interactive and collaborative HTML5 gene list enrichment analysis tool.* BMC Bioinformatics 2013;14:128.
- Liberzon A et al. *The Molecular Signatures Database (MSigDB) hallmark gene set collection.* Cell Syst 2015;1:417–425.
- Kanehisa M, Goto S. *KEGG: kyoto encyclopedia of genes and genomes.* Nucleic Acids Res 2000;28:27–30.
- Gillespie M et al. *The Reactome pathway knowledgebase 2022.* Nucleic Acids Res 2022;50:D687–D692.
