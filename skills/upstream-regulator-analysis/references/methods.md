# Statistical Methods: Upstream Regulator Analysis

The upstream-regulator workflow integrates two independent data layers:

- **Epigenomics** — ChIP-Atlas peak enrichment (>433,000 public ChIP-seq experiments)
- **Transcriptomics** — RNA-seq differential expression

and combines them into a **regulatory score** that ranks TFs by joint evidence
from binding enrichment, target-DE overlap, and directional concordance.
This document covers the math, the assumptions, and the failure modes
honestly.

---

## Step-by-Step Methodology

### Step 1: ChIP-Atlas peak enrichment

Up- and down-regulated DE gene lists are submitted separately to the
ChIP-Atlas Enrichment Analysis API. For each gene, gene-symbol → promoter
region (TSS ± distance) is resolved via Ensembl. The ChIP-Atlas server
performs a Fisher's exact test per experiment, comparing the overlap of
ChIP-seq peaks with the submitted regions vs a RefSeq background.

Output per experiment: **fold enrichment**, **p-value**, and **BH-corrected
q-value**.

### Step 2: TF aggregation

Enrichment results from up and down lists are merged. For each unique TF
(antigen), the best q-value across both directions is kept along with the
direction that produced it. TFs are ranked, and the top `N` (default 10)
passing `q < min_enrichment_qvalue` (default 0.05) advance to target-gene
retrieval.

### Step 3: Target gene retrieval

For each retained TF, pre-computed target gene tables are downloaded from
ChIP-Atlas. These tables contain MACS2-derived binding scores for every gene
in the genome, aggregated across all ChIP-seq experiments for that TF at the
chosen distance (TSS ± 5 kb default).

### Step 4: Regulon scoring

This is the novel integration logic. For each TF:

#### Fisher's exact test (target-DE enrichment)

2×2 contingency:

```
                 DE          not DE
 TF-bound        a              b           a + b = TF targets in background
 not TF-bound    c              d           c + d = non-targets in background
                a + c          b + d        N = total background
```

- `a` = TF targets that are DE
- `b` = TF targets that are not DE
- `c` = non-targets that are DE
- `d` = non-targets that are not DE
- background = all genes present in the DE file

One-sided test (`alternative="greater"`): are TF targets over-represented
among DE genes?

#### Directional concordance

Among TF targets that are DE, what fraction move in the dominant direction?

```
concordance = max(n_up, n_down) / (n_up + n_down)
```

Direction label:
- **Activator**: concordance > 0.6, majority up
- **Repressor**: concordance > 0.6, majority down
- **Mixed**: concordance ≤ 0.6

The 0.6 threshold requires at least 60% of bound DE genes to move one way.

#### Combined regulatory score

```
regulatory_score = -log10(fisher_p) × concordance × -log10(chip_q)
```

A high score requires evidence on all three axes:
1. **Binding enrichment** (`chip_q`) — TF binds near these genes more than expected
2. **Target-DE overlap** (`fisher_p`) — TF targets are enriched among DE genes
3. **Directional concordance** — bound DE genes move consistently

If any axis is weak (non-significant), the entire score collapses. This
multiplicative form is intentionally conservative — it prefers TFs with
modest but consistent evidence over TFs with extreme but uneven support.

---

## Statistical Considerations

### Background set

Fisher's test uses **all genes present in the DE file** as background
(typically 15,000–20,000 genes after upstream filtering). This represents
the "measured universe" — genes that *could have been* called DE but were
not. If the DE table is pre-filtered to a smaller universe, the background
shrinks accordingly and effect sizes inflate; document this when reporting.

### Multiple testing

- ChIP-Atlas enrichment p-values are already BH-corrected (per experiment)
- The per-TF Fisher's test is **not** corrected across TFs
- The combined regulatory score is a **ranking heuristic**, not a
  multi-test-corrected p-value

Use the score to rank; use the underlying Fisher p and ChIP q for inference.

### Independence assumption

Fisher's exact test assumes genes are sampled independently. In real biology
they are not — TF targets cluster in pathways. The test is still a useful
ranking metric but p-values are conservatively interpreted as approximations
rather than rigorous calibration.

### Known biases

1. **Well-studied TFs dominate.** TP53, MYC, CTCF have orders of magnitude
   more experiments than rare TFs and so produce more extreme enrichment
   signals on average.
2. **Cell-type heterogeneity.** ChIP-Atlas aggregates across cell types; a
   TF may bind very different genes in different contexts. Filter
   `cell_class` to the tissue / lineage of your data if available.
3. **Indirect targets.** A DE gene "bound" by a TF may not be directly
   regulated by it — the binding could be coincidental or the gene could
   be a secondary effect of a different TF.
4. **Activator/repressor over-simplification.** Many TFs do both, depending
   on context. The "mixed" label is appropriate for these; do not treat it
   as a failure.

---

## Comparison to IPA Upstream Regulator Analysis

Ingenuity Pathway Analysis (IPA) does conceptually similar upstream-regulator
inference using curated literature relationships. This skill differs:

| Feature | This skill | IPA |
|---|---|---|
| Evidence source | Experimental ChIP-seq (ChIP-Atlas) | Curated literature |
| Binding significance | Quantitative (ChIP enrichment q) | Binary |
| Direction call | Empirical concordance | Curated direction |
| Open / reproducible | Yes | Commercial / closed |
| Sample-bias risk | Toward popular TFs | Toward studied diseases |

Use the two as complementary: agreement between independent priors is the
strongest support; disagreement suggests scrutinizing the assumptions in
each.

---

## Diagnostic Checks

Before trusting a top hit, verify:

1. **Concordance is meaningful.** A TF flagged as activator with 4 up + 1
   down hit is uninformative; require at least 10 bound DE genes for stable
   direction calls.
2. **The TF's targets overlap your DE list materially.** If `pct_targets_de`
   is below 10%, you are mostly testing noise.
3. **The ChIP-Atlas cell type makes sense.** If you analysed liver RNA-seq
   and the top TF's strongest ChIP-Atlas signal comes from HEK293T, the
   evidence is structurally weaker.
4. **Independent priors agree.** Check the top hits against DoRothEA or
   decoupleR's curated TF activities. Agreement is corroborating; complete
   disagreement is a red flag.

---

## Worked Example

A typical estrogen-treatment DE table (MCF7 + estradiol, GSE51403) should
produce:

- **ESR1** at the top with a regulatory score in the hundreds (activator;
  concordance ~0.7–0.8; ChIP q very small)
- **ESR2** somewhere in the top 10 (smaller score, also activator)
- **GATA3**, **FOXM1**, **MYC** in the top 20 (varying directions
  depending on the cell line)

If ESR1 is not in the top 5, something is wrong: check that gene symbols are
HGNC, that the genome is hg38, and that DE thresholds did not collapse the
list to nothing.

---

## References

- Zou Z, et al. (2024) ChIP-Atlas 3.0. *Nucleic Acids Research*
  52(W1):W159–W166.
- Oki S, et al. (2018) ChIP-Atlas: a data-mining suite. *EMBO Reports*
  19(12):e46255.
- Fisher RA (1922) On the interpretation of χ². *Journal of the Royal
  Statistical Society* 85(1):87–94.
- Garcia-Alonso L, et al. (2019) Benchmark and integration of resources for
  the estimation of human transcription factor activities. *Genome Research*
  29(8):1363–1375. (DoRothEA — useful comparison prior)
