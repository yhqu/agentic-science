# Identifier Mapping — Symbol ↔ Entrez ↔ Ensembl

Gene identifier mismatches are a common silent failure mode. A query that returns "no enrichment" frequently traces back to an identifier mismatch rather than absent biology.

---

## The three identifier types

| Type | Example | Stability |
|---|---|---|
| Gene symbol | `TP53`, `BRCA1` | Unstable; symbols get renamed over time (HUGO updates) |
| Entrez gene ID | `7157`, `672` | Stable; assigned by NCBI |
| Ensembl gene ID | `ENSG00000141510`, `ENSG00000012048` | Stable within a release; versioned |

Recommendation: store and query in Entrez or Ensembl; convert to symbols only for human display.

---

## When mismatches happen

- Upstream DE pipeline gave you Ensembl IDs; downstream enrichment tool expects Entrez.
- Symbol-only gene list; some symbols are aliases or outdated (`SEPT1` was renamed to `SEPTIN1`).
- Symbols from one organism submitted with another's annotation database.
- Mouse vs human symbol case (`Trp53` mouse, `TP53` human).
- Version mismatch between Ensembl IDs (ENSG00000141510.15 vs ENSG00000141510.16).

---

## Conversion

### R (clusterProfiler + org.* annotation packages)

```r
library(clusterProfiler)
library(org.Hs.eg.db)

mapping <- bitr(symbols,
                fromType = "SYMBOL",
                toType = c("ENTREZID", "ENSEMBL"),
                OrgDb = org.Hs.eg.db)
```

Check the conversion rate:

```r
cat(sprintf("Mapped %d of %d symbols (%.1f%%)\n",
            nrow(mapping), length(symbols),
            100 * nrow(mapping) / length(symbols)))
```

If < 90% map, investigate. The biggest culprit is outdated symbols.

### Python (mygene)

```python
import mygene
mg = mygene.MyGeneInfo()
results = mg.querymany(symbols, scopes="symbol", fields="entrezgene,ensembl.gene",
                      species="human")
```

### Bioconductor AnnotationDbi

```r
library(AnnotationDbi)
library(org.Hs.eg.db)
mapIds(org.Hs.eg.db, keys = symbols, column = "ENTREZID",
       keytype = "SYMBOL", multiVals = "first")
```

---

## Choose `multiVals` carefully

Some symbols map to multiple Entrez IDs (1-to-many). Options:

- `"first"`: take the first match. Default and reasonable for most cases.
- `"list"`: return a list per input.
- `"asNA"`: return NA for ambiguous mappings.
- `"filter"`: drop ambiguous symbols entirely.

Document which one you chose. For ORA/GSEA, dropping ambiguous symbols (`"filter"`) is the most conservative.

---

## Multi-mapping pitfalls

The reverse — multiple symbols mapping to the same Entrez — also happens. Two symbols (e.g., a primary and an alias) point to the same gene. When you have a list of symbols, deduplicate after conversion:

```r
mapping <- unique(mapping[, c("ENTREZID")])
```

---

## Ensembl version stripping

Ensembl IDs often have a version suffix: `ENSG00000141510.15`. Many tools expect the un-versioned form. Strip with:

```r
ensembl_no_version <- sub("\\..*$", "", ensembl_ids)
```

```python
ensembl_no_version = ensembl_ids.str.replace(r"\..*", "", regex=True)
```

---

## Cross-species mapping

For mouse → human:

```r
library(biomaRt)
human <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
mouse <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")
homologs <- getLDS(attributes = c("mgi_symbol"),
                   filters = "mgi_symbol", values = mouse_symbols,
                   mart = mouse,
                   attributesL = c("hgnc_symbol"), martL = human)
```

Or use `homologene` (R) for a static homology table. For finer resolution, OMA or InParanoid orthology databases.

Caveat: homology is many-to-many and species-specific. Don't assume 1:1.

---

## Diagnostic checklist

For any unexpected "no enrichment" result:

- [ ] What identifier type is in the gene list?
- [ ] What identifier type does the gene-set database use?
- [ ] If they differ, was conversion done? What was the success rate?
- [ ] Is the universe in the same identifier type as the gene list?
- [ ] Are Ensembl IDs versioned in one source and unversioned in another?
- [ ] Are there duplicates after conversion that need deduplication?
- [ ] Was the right species' annotation database used?
- [ ] If aliases are involved, is the most-up-to-date symbol being used (HUGO)?

---

## Stable, recommended setup

Pick one identifier type, convert at the boundary, and stay in it for the rest of the analysis:

```r
de_entrez <- bitr(de_symbols, fromType = "SYMBOL",
                  toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
universe_entrez <- bitr(rownames(deseq_results), fromType = "SYMBOL",
                        toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

ora <- enrichKEGG(gene = de_entrez, universe = universe_entrez,
                  organism = "hsa")
```

Convert back to symbols at the *end* for human-readable output, not in the middle.

---

## References

- Carlson M. *org.Hs.eg.db*: Bioconductor annotation data package for human.
- Yates AD et al. *Ensembl 2020.* Nucleic Acids Res 2020;48:D682–D688.
- Tweedie S et al. *Genenames.org: the HGNC and VGNC resources.* Nucleic Acids Res 2021;49:D939–D946.
