---
id: "skill_8bb71c9b923346e1aef6901f87def083"
name: "upstream-regulator-analysis"
display-name: "Upstream Regulator Analysis (ChIP-Atlas × DE)"
short-description: "Identify transcription factors driving a differential-expression result by integrating ChIP-Atlas peak enrichment with a Fisher's-exact overlap test and a directional concordance signal (activator vs repressor). Use when you have bulk RNA-seq DE results and want a mechanistic TF-level interpretation beyond gene-set enrichment."
category: "multi_omics"
keywords: "transcription factor, upstream regulator, chip-atlas, de results, regulon, activator, repressor, fisher exact, regulatory score"
version: "1.0"
last-updated: "2026-05-20"
---

# Upstream Regulator Analysis

Given a list of differentially expressed genes, this skill identifies the transcription factors whose binding patterns (from ChIP-Atlas's 433,000+ public ChIP-seq experiments) best explain the observed expression changes. It produces a ranked, evidence-weighted list of candidate upstream regulators, each labelled as a likely activator, repressor, or mixed regulator based on the direction of its bound targets.

The integration sits in the gap between pure gene-set enrichment (which tells you "these genes are over-represented in pathway X") and full GRN inference (which is expensive and needs single-cell data). The output is one ranked table plus a few diagnostic plots — small, fast, and interpretable.

## When to Use This Skill

Use when:
- You have **bulk RNA-seq DE results** (DESeq2, edgeR, or limma output) for a treatment vs control comparison
- You want **TF-level mechanistic interpretation** — "which TF activity changed?"
- You want to distinguish **activators** (bound targets upregulated) from **repressors** (bound targets downregulated)
- You are working on a **species and genome in ChIP-Atlas**: hg38, hg19, mm10, mm9, rn6, dm6, dm3, ce11, ce10, sacCer3
- You have **internet access** and ~15–25 minutes for the API to run

Do not use when:
- The data is **single-cell** — use `grn-pyscenic` or per-cluster pseudobulk DE first
- The species is **not in ChIP-Atlas** — no binding data to integrate against
- You only need **histone-mark binding** — that's `chip-atlas-peak-enrichment` alone
- You need **causal inference** — this gives evidence-weighted associations, not causality

## Quick Start

```python
from scripts.load_example_data import load_example_data
from scripts.run_integration_workflow import run_integration_workflow
from scripts.generate_all_plots import generate_all_plots
from scripts.export_all import export_all

de_data = load_example_data(source="estrogen")   # GSE51403: estradiol-treated MCF7
results = run_integration_workflow(de_data, genome="hg38", output_dir="regulator_results")
generate_all_plots(results, output_dir="regulator_results")
export_all(results, output_dir="regulator_results")
```

Expected runtime: **15–25 minutes** (the ChIP-Atlas Enrichment API polls; target-gene downloads happen sequentially). Expected top regulator for estrogen: **ESR1**. For the dexamethasone example (`source="airway"`): **NR3C1**.

## Installation

```bash
pip install pandas numpy scipy requests matplotlib seaborn reportlab
```

| Package | Version | License | Commercial use | Install |
|---|---|---|---|---|
| pandas | >=1.5 | BSD-3 | yes | `pip install pandas` |
| numpy | >=1.21 | BSD-3 | yes | `pip install numpy` |
| scipy | >=1.9 | BSD-3 | yes | `pip install scipy` |
| requests | >=2.28 | Apache-2.0 | yes | `pip install requests` |
| matplotlib | >=3.6 | PSF | yes | `pip install matplotlib` |
| seaborn | >=0.12 | BSD-3 | yes | `pip install seaborn` |
| reportlab | >=3.6 | BSD | yes | `pip install reportlab` (optional) |

Sibling-skill dependencies: the integration workflow imports helpers from `chip-atlas-peak-enrichment` (enrichment API) and `chip-atlas-target-genes` (target-gene downloads). Install both alongside this skill.

## Inputs

Required:
- **DE results table** (CSV or TSV) with columns for gene symbol, log2 fold change, and adjusted p-value. Column names are auto-detected:
  - DESeq2: `log2FoldChange`, `padj`
  - edgeR: `logFC`, `FDR`
  - limma: `logFC`, `adj.P.Val`
- **Genome assembly**: one of `hg38`, `hg19`, `mm10`, `mm9`, `rn6`, `dm6`, `dm3`, `ce11`, `ce10`, `sacCer3`

Optional / tuning:
- `padj_threshold` (default 0.05) and `log2fc_threshold` (default 1.0) define what counts as DE
- `max_tfs` (default 10) caps how many top-enriched TFs get full target-gene retrieval
- `min_enrichment_qvalue` (default 0.05) limits which TFs proceed past the enrichment step
- `min_targets_overlap` (default 3) sets the minimum DE-target overlap to score a TF

## Outputs

Ranked results:
- **`regulon_scores_all.csv`** — every scored TF with regulatory score, Fisher p, odds ratio, concordance, direction, ChIP-Atlas q-value, target counts
- **`regulon_scores_top.csv`** — top 20 by regulatory score
- **`target_overlaps.csv`** — long-form table: TF × target gene with DE direction

Intermediate / diagnostic:
- **`enrichment_up.csv`** / **`enrichment_down.csv`** — raw ChIP-Atlas Enrichment API output for each direction
- **`analysis_object.pkl`** — pickled dict with regulon scores, target data, DE data, and parameters

Visualizations (PNG + SVG):
- **`upstream_regulators_top_regulators`** — bar chart of top TFs by regulatory score
- **`upstream_regulators_target_overlap`** — stacked bars of bound-target up/down classification per TF
- **`upstream_regulators_evidence_scatter`** — Fisher significance vs ChIP enrichment, with TF labels
- **`upstream_regulators_heatmap`** — clustermap of TFs × evidence axes

Reports:
- **`summary_report.md`** — text summary
- **`analysis_report.pdf`** — Introduction, Methods, Results (with embedded figures), Conclusions (requires reportlab)

Downstream consumers: **functional-enrichment-from-degs** (pathway enrichment on target sets), **chip-atlas-target-genes** (cell-type-specific binding for top TFs), **grn-pyscenic** (single-cell validation in matched data).

## Clarification Questions

⚠️ **CRITICAL: ASK THIS FIRST**

1. **Do you want to test with example data or analyze your own DE results?** Three example datasets are available:
   - `source="estrogen"` — real GSE51403 estradiol-treated MCF7 cells. Expected top hit: **ESR1**.
   - `source="airway"` — real GSE52778 dexamethasone-treated airway smooth muscle. Expected top hit: **NR3C1**.
   - `source="synthetic"` — small fast offline TP53-driven set; useful for plumbing-only tests.
   Otherwise, the user provides a DE results CSV.
2. **Genome / species?** Default hg38. Other supported: hg19, mm10, mm9, rn6, dm6, dm3, ce11, ce10, sacCer3.
3. **DE thresholds?** Defaults are `padj < 0.05` and `|log2FC| > 1`. Adjust both if the DE list is unusually large or small.
4. **How many TFs to investigate?** `max_tfs=10` is the standard; raise to 20 for a more thorough scan, lower to 5 for speed.
5. **Cell-type filter?** `cell_class="All cell types"` pools across all ChIP-Atlas experiments. To restrict to a tissue or cell type, see the ChIP-Atlas cell class taxonomy and pass the relevant string.

## Standard Workflow

1. **Load DE results.** `load_de_results()` auto-detects DESeq2 / edgeR / limma columns, splits into up / down / background sets, and reports the counts.
2. **Run the integration.** `run_integration_workflow()`:
   1. Submit up-regulated genes to ChIP-Atlas Enrichment API → ranked list of TFs
   2. Submit down-regulated genes → second ranked list
   3. Aggregate the two: best q-value per unique TF, top-N retained
   4. Download per-TF target gene sets from ChIP-Atlas
   5. Score each TF: Fisher's exact test for target-DE overlap, directional concordance, combined regulatory score
3. **Visualize.** `generate_all_plots()` produces top-regulator bars, per-TF target-direction stacks, the evidence scatter, and the heatmap.
4. **Export.** `export_all()` writes CSVs, the pickle bundle, the markdown summary, and (if reportlab installed) the PDF.

All four functions compose. The hot path is the API polling — once your network round-trip is paid, scoring and visualization take seconds.

## When Scripts Fail

1. **Fix and retry (90%)**: missing sibling skill, network timeout, wrong genome string, gene-symbol mismatch (e.g. ENSEMBL IDs instead of HGNC symbols in the DE file).
2. **Edit the script (5%)**: relax `min_enrichment_qvalue` to 0.10 if no TFs pass the default cutoff; adjust `max_tfs` if the API rate-limits.
3. **Reference and adapt (4%)**: read `references/methods.md` for the regulatory-score formula and re-implement in your own pipeline.
4. **From scratch (1%)**: rare; usually means ChIP-Atlas is down or the species is unsupported.

## Decision Points

DE thresholds:
- **Default**: padj < 0.05 AND |log2FC| > 1. Works for most clean RNA-seq comparisons.
- **Strict** (small DE list): padj < 0.01, |log2FC| > 1.5 — better for high-replicate experiments
- **Lenient** (small DE list at default): padj < 0.1, |log2FC| > 0.5 — recovers more candidates when DE is subtle

`max_tfs`:
- 10 default — covers the obvious story without paying for marginal candidates
- 5 for speed
- 20 for comprehensiveness; tail-end TFs are usually less reliable

Cell class filter:
- `All cell types` aggregates across the entire ChIP-Atlas — broad signal, low specificity
- A specific class (e.g. `Blood`) restricts to relevant ChIP-seq, sharpening the signal for matched studies
- See the ChIP-Atlas cell-class taxonomy at https://chip-atlas.org/peak_browser

Direction call thresholds:
- **Activator**: concordance > 0.6 with majority up-regulated
- **Repressor**: concordance > 0.6 with majority down-regulated
- **Mixed**: concordance ≤ 0.6 — context-dependent or mis-classified; treat as ambiguous

## Common Issues

| Symptom | Cause | Resolution |
|---|---|---|
| `ImportError: chip-atlas-peak-enrichment scripts not found` | Sibling skill not installed alongside | Install both `chip-atlas-peak-enrichment` and `chip-atlas-target-genes` at the same level as this skill |
| ChIP-Atlas API returns 400 | Empty `cell_class` or unsupported genome | Pass `cell_class="All cell types"`; verify genome is in the supported list |
| "Both enrichment analyses failed" | <3 DE genes per direction | Loosen DE thresholds; verify the input is per-gene DE, not per-transcript |
| No TFs above q-value cutoff | Stringent cutoff, weak biology, or wrong gene symbols | Raise `min_enrichment_qvalue` to 0.10; confirm symbols are HGNC (human) not ENSEMBL |
| Target-gene download timeout | Slow connection or busy server | Script retries; if persistent, run smaller `max_tfs` and re-run |
| No TFs have target data | Top hits are histone marks, not TFs | Keep `antigen_class="TFs and others"`; histone marks (H3K27ac etc.) are filtered out by default |
| Regulator score very low (<20) | Weak overlap or low ChIP-Atlas q | Interpret with caution; cross-check with literature TF activity tools (DoRothEA, decoupleR) |
| Unexpected top regulator | DE list driven by lineage / batch | Re-check DE design; confounding by cell-cycle or batch shows up as ubiquitous TFs (E2F, MYC) |
| All TFs flagged as "mixed" | Roughly equal up + down targets per TF | Often correct: many TFs activate some targets and repress others. Inspect target overlaps directly |
| Slow analysis (>30 min) | Many TFs × slow per-TF target download | Reduce `max_tfs` to 5; the marginal hits rarely change the story |
| Heatmap labels overlap | Many TFs, small figure size | Increase figure dpi or reduce `max_tfs` |
| SVG plot missing | matplotlib SVG backend unavailable | Benign — PNG is always produced |

## Best Practices

- **Submit per-direction**. Up- and down-regulated genes are submitted separately to ChIP-Atlas so the integration can preserve direction; do not merge them.
- **State the background**. Fisher's exact test uses all genes in the DE file as the background. If your DE table is pre-filtered, document that — it changes the expected hit rate.
- **Cross-check the top hit**. If the top regulator is a poorly-characterized TF, look at the per-target table directly. A handful of strong targets and many noisy ones produces inflated scores.
- **Interpret "mixed" honestly**. Many TFs are genuinely context-dependent. A mixed call is not a failure of the analysis.
- **Pair with curated networks**. Compare top hits against DoRothEA / decoupleR results. Agreement between independent priors increases confidence.
- **Record the parameters**. `padj_threshold`, `log2fc_threshold`, `genome`, `cell_class`, `max_tfs` all affect the result — log them with every report.

## Suggested Next Steps

- **chip-atlas-target-genes** — pull cell-type-specific binding for the top TFs to refine the regulatory call (was the binding from a relevant cell line?)
- **functional-enrichment-from-degs** — enrich the target-gene sets of top TFs against pathways for biological interpretation
- **grn-pyscenic** — if you have matched single-cell data, validate the bulk-derived regulators with single-cell co-expression
- **literature-preclinical** — search PubMed for the top TFs in your disease context

## Related Skills

- **chip-atlas-peak-enrichment** — component skill used internally; can be run alone for binding-only enrichment
- **chip-atlas-target-genes** — component skill; used to retrieve per-TF target gene lists
- **bulk-rnaseq-counts-to-de-deseq2** — upstream; produces the DE table this skill consumes
- **functional-enrichment-from-degs** — complementary; pathway enrichment on target subsets
- **grn-pyscenic** — single-cell GRN alternative; complementary signal source

## References

Files under `references/`:
- `methods.md` — Fisher's exact test details, directional concordance threshold, combined regulatory score formula, statistical caveats, comparison to IPA-style approaches

Primary citations:
- Zou Z, et al. (2024) ChIP-Atlas 3.0: a data-mining suite to analyze the relationships between transcription factors and genomes. *Nucleic Acids Research* 52(W1):W159–W166.
- Oki S, et al. (2018) ChIP-Atlas: a data-mining suite powered by full integration of public ChIP-seq data. *EMBO Reports* 19(12):e46255.
- Fisher RA (1922) On the interpretation of χ² from contingency tables, and the calculation of P. *Journal of the Royal Statistical Society* 85(1):87–94.

External resources:
- ChIP-Atlas portal: https://chip-atlas.org
- Peak-enrichment tool: https://chip-atlas.org/enrichment_analysis
- Target-gene browser: https://chip-atlas.org/target_genes
