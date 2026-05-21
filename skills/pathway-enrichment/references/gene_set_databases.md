# Gene Set Databases — When to Use Which

A practical comparison of the major gene-set sources, with notes on coverage, redundancy, and licensing.

---

## MSigDB

The Molecular Signatures Database from the Broad Institute. The most cited source for GSEA.

### Collections

| Collection | Description | Size |
|---|---|---|
| H (Hallmark) | 50 curated high-confidence biological themes | small, clean |
| C1 | Positional gene sets (cytogenetic bands) | ~300 |
| C2 | Curated gene sets (literature, online pathway dbs) | ~6 000 |
| C2:CP | Canonical pathways (KEGG, Reactome, BioCarta, etc.) | ~3 000 |
| C3 | Regulatory targets (TF and miRNA targets) | ~3 700 |
| C5 | Gene Ontology (BP, MF, CC) | ~14 000 |
| C6 | Oncogenic signatures | ~189 |
| C7 | Immunologic signatures | ~5 200 |
| C8 | Cell-type signatures | ~700 |

### When to use

- **Hallmark (H)** is the right default for high-level interpretation. 50 sets means the multiple-testing burden is small and the results are interpretable.
- **C2:CP** consolidates KEGG / Reactome / BioCarta into one query.
- **C7** is the go-to for immunology — curated signatures from published immune studies.
- **C8** for single-cell context — cell-type marker sets.

### Versioning

Pin the version: `v2024.1.Hs` for human, `v2024.1.Mm` for mouse. Reproducibility requires the version.

### Licensing

Creative Commons Attribution 4.0 with attribution requirement. Requires Broad account creation for download. Commercial use permitted.

### Access

In R:

```r
library(msigdbr)
m_df <- msigdbr(species = "Homo sapiens", category = "H")
gene_sets <- split(m_df$entrez_gene, m_df$gs_name)
```

In Python (gseapy):

```python
import gseapy as gp
gp.prerank(rnk=ranked, gene_sets="MSigDB_Hallmark_2020", outdir="out")
```

---

## KEGG

Kyoto Encyclopedia of Genes and Genomes. Mechanistic signaling and metabolic pathways.

### Coverage

- ~360 human pathways spanning signaling (e.g., MAPK, PI3K-AKT, TGF-beta), metabolism, disease maps, drug targets.
- Pathway sizes typically 20–200 genes.

### When to use

- Canonical signaling questions: "is the MAPK pathway activated?"
- Drug-target context: KEGG includes drug pathways that other databases lack.

### Pitfalls

- KEGG-legacy data is freely available; current KEGG REST has API restrictions for academic use. Bulk commercial use requires a license.
- Pathways have overlapping membership (a gene can be in multiple).
- KEGG is updated less frequently than Reactome; some pathways feel dated.

### Access

```r
library(clusterProfiler)
ora <- enrichKEGG(gene = de, organism = "hsa", ...)
```

For commercial use without API restrictions: use the KEGG-legacy sets bundled in MSigDB C2:CP_KEGG_LEGACY.

---

## Reactome

A curated, hierarchical pathway database with detailed mechanistic content.

### Coverage

- ~2 500 human reactions / pathways across signaling, metabolism, cell cycle, disease.
- Hierarchical: pathways nest into smaller "reactions". A test against Reactome at the pathway level (level 1–2) gives broad-stroke results; deeper levels give specific mechanisms.

### When to use

- Mechanism-focused questions where KEGG is too coarse.
- Want detailed annotation (catalytic activity, regulator/substrate relationships).
- Want a free, openly-licensed alternative to KEGG.

### Access

```r
library(ReactomePA)
enrichPathway(gene = de_entrez, organism = "human", pvalueCutoff = 0.05)
gsePathway(geneList = ranked, organism = "human", pvalueCutoff = 0.05)
```

### Licensing

Creative Commons Attribution 4.0; fully open for commercial use.

---

## Gene Ontology (GO)

A controlled vocabulary of gene function, organized into three sub-ontologies.

### Sub-ontologies

| Sub-ontology | What it captures |
|---|---|
| Biological Process (BP) | High-level biological objectives ("cell cycle progression") |
| Molecular Function (MF) | Specific molecular activities ("kinase activity") |
| Cellular Component (CC) | Subcellular location ("mitochondrial inner membrane") |

### When to use

- Broad coverage when you don't know what to look for.
- Molecular Function for protein-level inference (e.g., predicted kinases in a list).
- Cellular Component for localization signal.

### Pitfalls

- BP has heavy redundancy: many overlapping terms describing similar biology.
- Annotation depth varies by gene; well-studied genes (TP53) have hundreds of annotations, less-studied genes have few. This biases enrichment.
- "Inheritance" of annotation: a parent term inherits all children's genes, so very general terms (e.g., "biological_process") are huge and meaningless.

### Reducing redundancy

Use semantic-similarity reduction:

```r
library(GOSemSim)
library(simplifyEnrichment)
simplified <- simplifyGO(ora_go@result, method = "Wang")
```

Or use higher-level Slim terms (GO Slim).

### Access

```r
library(clusterProfiler)
library(org.Hs.eg.db)
ora_go <- enrichGO(gene = de_entrez, OrgDb = org.Hs.eg.db, ont = "BP",
                   pvalueCutoff = 0.05, pAdjustMethod = "BH")
```

### Licensing

Creative Commons Attribution 4.0 since 2018; fully open.

---

## BioCarta, WikiPathways

Smaller, lower-cost alternatives. Both available via MSigDB C2:CP.

- **BioCarta**: legacy pathway diagrams; canonical signaling.
- **WikiPathways**: community-curated; uneven coverage, active for some areas (lipid metabolism, plant biology).

Use as supplementary; rarely the primary source.

---

## Custom GMT files

For project-specific gene sets (e.g., a regulon, a curated immune signature, in-house annotations):

```r
gene_sets <- read.gmt("path/to/custom.gmt")
ora <- enricher(gene = de, TERM2GENE = gene_sets)
gsea <- GSEA(geneList = ranked, TERM2GENE = gene_sets)
```

GMT format:
```
SET_NAME    description    GENE1    GENE2    GENE3
```

---

## Comparison table

| Source | Coverage | Redundancy | License | Best for |
|---|---|---|---|---|
| MSigDB Hallmark | 50 sets, broad themes | low | Creative Commons 4.0 | High-level summary, default |
| MSigDB C2:CP | ~3 000 sets, multiple sources | moderate | Creative Commons 4.0 | Mechanism without picking source |
| KEGG | 360 pathways, mechanism + disease | low-moderate | restricted | Drug targets, canonical signaling |
| Reactome | 2 500 hierarchical | high (hierarchical structure) | Creative Commons 4.0 | Detailed mechanism, free alternative to KEGG |
| GO BP | huge | very high | Creative Commons 4.0 | Broad function search |
| GO MF | medium | moderate | Creative Commons 4.0 | Protein-level inference |
| BioCarta | small, legacy | low | varies | Supplementary |
| WikiPathways | moderate, uneven | moderate | Creative Commons 3.0 | Niche areas (lipid metab, plant) |

---

## Recommended starting strategy

1. Run MSigDB Hallmark first for high-level themes.
2. Drill down with KEGG (or Reactome for free) for mechanistic detail.
3. Use GO MF for protein-class inference.
4. Add C7 (MSigDB) for immune contexts.
5. Add C8 (MSigDB) for single-cell contexts.

Report Hallmark + one mechanism database as the headline finding. Use the others as supplementary.

---

## References

- Liberzon A et al. *The Molecular Signatures Database (MSigDB) hallmark gene set collection.* Cell Syst 2015;1:417–425.
- Kanehisa M et al. *KEGG for taxonomy-based analysis of pathways and genomes.* Nucleic Acids Res 2023;51:D587–D592.
- Gillespie M et al. *The Reactome pathway knowledgebase 2022.* Nucleic Acids Res 2022;50:D687–D692.
- Ashburner M et al. *Gene Ontology: tool for the unification of biology.* Nat Genet 2000;25:25–29.
- Martens M et al. *WikiPathways: connecting communities.* Nucleic Acids Res 2021;49:D613–D621.
