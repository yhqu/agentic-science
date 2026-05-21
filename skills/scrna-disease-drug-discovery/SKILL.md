---
id: "skill_96b622c3b9cc41b78022d512823303e1"
name: "scrna-disease-drug-discovery"
display-name: "scRNA-seq Disease & Drug Target Discovery"
short-description: "Integrate scRNA-seq differential expression, pathway enrichment, and ligand–receptor analysis with human genetic evidence (Open Targets, GeneBass, TWAS, eQTL) to prioritize disease drug targets. Use when you have disease-vs-control single-cell data and want a ranked list of druggable targets backed by convergent multi-omics evidence."
category: "transcriptomics"
keywords: "scrnaseq, drug discovery, target prioritization, open targets, pseudobulk de, gsea, liana, ligand receptor, gwas, twas, eqtl, genebass, decoupler"
version: "1.0"
last-updated: "2026-05-20"
---

# scRNA-seq Disease & Drug Target Discovery

End-to-end pipeline that takes annotated disease-vs-control scRNA-seq, computes cell-type-resolved differential expression, runs pathway enrichment and ligand–receptor analysis, layers in human genetic evidence, and ranks druggable targets by convergent multi-omics score. Designed to chain directly off `scrnaseq-scanpy-core-analysis`.

The bundled demo is GSE195452 — systemic sclerosis skin biopsies — which exercises every step.

## When to Use This Skill

Use this skill when:

- You have a disease-vs-control scRNA-seq dataset (annotated `.h5ad` with cell types, condition, sample IDs) and want a ranked list of therapeutic targets.
- You need cell-type-resolved insights — which cell types drive disease, which targets are specific to fibroblasts vs immune cells, etc.
- You want to integrate transcriptomic evidence with human genetic evidence (Open Targets GWAS/ClinVar, GeneBass rare variant burden, TWAS Atlas, eQTL Catalogue, L2G) into a single composite score.
- You want druggability annotations (Open Targets tractability, known drugs, genetic constraint) overlaid on the ranking.

Do NOT use this skill for:

- **Cell type annotation only.** Use `scrnaseq-scanpy-core-analysis` for that.
- **Genetic-first target discovery without single-cell data.** Use `genetic-target-hypothesis`.
- **Gene regulatory networks.** Use `grn-pyscenic`.
- **Spatial transcriptomics.** Use `spatial-transcriptomics`.
- **Bulk RNA-seq** disease analyses. Use `bulk-rnaseq-counts-to-de-deseq2` plus `functional-enrichment-from-degs`.

## Quick Start

```python
from scripts.load_data import load_demo_ssc_data
from scripts.pseudobulk_de import run_pseudobulk_de, get_disease_signature_genes
from scripts.pathway_enrichment import run_pathway_analysis
from scripts.ligand_receptor import run_lr_analysis
from scripts.genetic_evidence import collect_genetic_evidence, get_top_gwas_genes, assess_gwas_genes_in_adata
from scripts.query_opentargets import query_target_annotations
from scripts.target_scoring import score_targets_simple
from scripts.generate_visualizations import generate_all_plots
from scripts.export_results import export_all

adata = load_demo_ssc_data()
de_results = run_pseudobulk_de(adata, reference="Healthy", layer="counts")
pathway_results = run_pathway_analysis(adata, de_results)
lr_results = run_lr_analysis(adata)

sig = get_disease_signature_genes(de_results)
candidates = list({g for genes in sig.values() for g in genes})[:200]
genetic = collect_genetic_evidence(candidates, "systemic sclerosis")
gwas_genes = get_top_gwas_genes("systemic sclerosis", n=20)
gwas_context = assess_gwas_genes_in_adata(adata, gwas_genes, de_results=de_results)

scores = score_targets_simple({
    "de": de_results, "pathway": pathway_results,
    "lr": lr_results, "genetic": genetic,
})
generate_all_plots(adata, de_results, pathway_results, lr_results, genetic, scores,
                    gwas_context_df=gwas_context, output_dir="results")
export_all(adata, de_results, pathway_results, lr_results, genetic, scores,
            output_dir="results")
```

Runtime: ~20–40 min on the demo, dominated by API queries (Open Targets, TWAS Atlas, eQTL Catalogue) and LIANA permutations.

## Installation

| Package      | Version | License        | Commercial use | Install command                |
| ------------ | ------- | -------------- | -------------- | ------------------------------ |
| scanpy       | ≥ 1.10  | BSD-3-Clause   | Permitted      | `pip install scanpy`           |
| anndata      | ≥ 0.10  | BSD-3-Clause   | Permitted      | `pip install anndata`          |
| pydeseq2     | ≥ 0.4   | MIT            | Permitted      | `pip install pydeseq2`         |
| decoupler    | ≥ 1.6   | MIT            | Permitted      | `pip install decoupler`        |
| liana        | ≥ 1.0   | BSD-3-Clause   | Permitted      | `pip install liana`            |
| gseapy       | ≥ 1.1   | BSD-3-Clause   | Permitted      | `pip install gseapy`           |
| requests     | ≥ 2.31  | Apache-2.0     | Permitted      | `pip install requests`         |
| pyarrow      | ≥ 14.0  | Apache-2.0     | Permitted      | `pip install pyarrow`          |
| matplotlib   | ≥ 3.7   | PSF            | Permitted      | `pip install matplotlib`       |
| seaborn      | ≥ 0.13  | BSD-3-Clause   | Permitted      | `pip install seaborn`          |
| adjustText   | ≥ 1.0   | MIT            | Permitted      | `pip install adjustText`       |
| numpy        | ≥ 1.23  | BSD-3-Clause   | Permitted      | `pip install numpy`            |
| pandas       | ≥ 2.0   | BSD-3-Clause   | Permitted      | `pip install pandas`           |

`pip install scanpy anndata pydeseq2 decoupler liana gseapy requests pyarrow matplotlib seaborn adjustText` covers the full pipeline. Add `scrublet celltypist harmonypy` if you'll preprocess raw data internally.

## Inputs

**Required:**

- Annotated `.h5ad` with cell-type labels, condition labels, and sample IDs. Output of `scrnaseq-scanpy-core-analysis` works directly.
  - Minimum: ≥ 3 cell types, ≥ 10 cells per type, 2 conditions (disease + control), ≥ 2 samples per condition.

Or:

- Raw / filtered count matrix (10X / `.h5` / CSV) — the skill will preprocess internally via `scripts/preprocess.py`.

**Required metadata columns:**

- `cell_type` (or user-specified) — annotations.
- `condition` (or user-specified) — disease status (e.g., `"SSc"`, `"Healthy"`).
- `sample_id` (or user-specified) — biological replicate IDs for pseudobulk DE.

**Optional:**

- Disease name (drives Open Targets EFO lookup; default inferred from condition labels).
- Species: human (default) or mouse (limits genetic evidence queries — they're human-only).

## Outputs

**Ranked target list:**

- `ranked_targets.csv` — every scored target with per-component scores (DE, pathway, L–R, cell-type specificity, genetic, druggability), composite score, priority tier, convergence flag.
- `target_evidence_cards.json` — per-target evidence summaries for report generation.

**Per-cell-type DE:**

- `de_results_<celltype>.csv` — DE results per cell type (gene, log2FC, padj, baseMean, n_samples).
- `de_summary.csv` — cross-cell-type DEG summary.

**Pathway analysis:**

- `pathway_enrichment_<celltype>.csv` — GSEA results per cell type.
- `pathway_activity_scores.csv` — decoupler pathway activity matrix.

**Ligand–receptor:**

- `lr_interactions.csv` — all significant interactions with source/target cell types and consensus rank.
- `lr_disease_specific.csv` — disease-enriched interactions (disease vs control delta).

**Genetic evidence:**

- `genetic_ot_disease_genetics.csv` — Open Targets GWAS / ClinVar / gene burden.
- `genetic_twas_associations.csv` — TWAS Atlas hits.
- `genetic_summary.csv` — integrated per-gene genetic score.

**Analysis artifacts:**

- `adata_analyzed.h5ad` — AnnData with DE / pathway results in `.uns`.
- `analysis_manifest.json` — timestamp, parameters, per-step timing, output paths.

**Figures (PNG + SVG at 300 DPI):**

- UMAP overview by cell type and condition.
- Per-cell-type volcano plots.
- DEG heatmap across cell types (gene symbols, sorted by significance).
- Pathway activity heatmap (sorted by max |NES|, not alphabetical).
- L–R dot plot (disease-relevant interactions prioritised).
- Multi-omics convergence heatmap (targets × evidence types).
- Target ranking bar chart.
- GWAS gene landscape (expression of top GWAS genes across cell types).

**Reports:**

- `drug_discovery_report.pdf` — methods, results, figures, conclusions.

PDF style rules apply: US Letter, no Unicode superscripts (use `3.4e-06`), figures ≥ 80% page width, headings glued to first paragraph.

## Clarification Questions

**⚠️ CRITICAL: ASK THIS FIRST**

**Q1. Where is the annotated `.h5ad`, or run the demo?**

- Path to your annotated AnnData with cell types + condition + sample IDs?
- Or use the bundled demo: GSE195452 systemic sclerosis skin biopsies (165 donors, SSc + healthy)?

If demo, parameters are pre-set — skip Q2–Q4 and start the workflow.

**Q2. Metadata columns.** (User data only.)

- Cell-type column? (default `cell_type`)
- Condition column? (default `condition`)
- Sample ID column? (default `sample_id`)

**Q3. Disease context.** (User data only.)

- What disease? Needed for Open Targets EFO lookup, GWAS gene retrieval, and pathway context.
- Species: human (default) or mouse?

**Q4. Analysis scope.**

- **(a) Full pipeline with genetic evidence** — DE + pathways + L–R + genetics + scoring. Recommended.
- **(b) Transcriptomics only** — DE + pathways + L–R, no API calls. Faster (5–10 min) when you've already done the genetic side or don't need it.
- **(c) Custom** — specify which analyses.

## Data integrity rules

Single hard rule:

> **Never reconstruct results from memory.** Every quantitative value in the final report must be read from a CSV on disk, not from session notes.

If the kernel crashed mid-pipeline:

1. Stop. Don't type numbers from memory.
2. Look for partial CSVs in the output directory — each step saves incrementally (per-cell-type DE, per-cell-type GSEA, `ranked_targets.csv`).
3. If files are missing, re-run the step from `adata_analyzed.h5ad`. That's the checkpoint.
4. Never hardcode `[("GENE1", 0.82, "HIGH"), ...]` lists from your notes.

## Standard Workflow

Scripts under `scripts/` are canonical. Use them. The functions encode the right defaults — DESeq2 → Wilcoxon fallback, GSEA quality gates, adaptive reweighting in target scoring, GWAS gene cell-type bridging.

### Step 1 — Load and checkpoint

```python
# (A) demo data
from scripts.load_data import load_demo_ssc_data
adata = load_demo_ssc_data()

# (B) pre-annotated user .h5ad
from scripts.load_data import load_annotated_h5ad
adata = load_annotated_h5ad(
    "path/to/adata.h5ad",
    celltype_key="cell_type",
    condition_key="condition",
    sample_key="sample_id",
)

# (C) raw data (will preprocess internally)
from scripts.load_data import load_raw_data
from scripts.preprocess import run_preprocessing_pipeline
adata = load_raw_data("path/to/data")
adata = run_preprocessing_pipeline(adata, species="human")

# CHECKPOINT — write to disk immediately for crash resilience
import os
os.makedirs("results", exist_ok=True)
adata.write_h5ad("results/adata_processed.h5ad")
```

Expect: `"Data loaded successfully! N cells, M genes, K cell types, C conditions"`.

### Step 2 — Differential expression, pathways, L–R

Use **all available samples**. Statistical power comes from biological replicates, not cell count. For > 100k cells, subsample cells within samples (2000–5000 per cell type per condition) but never drop entire samples.

```python
from scripts.pseudobulk_de import run_pseudobulk_de, get_disease_signature_genes
from scripts.pathway_enrichment import run_pathway_analysis
from scripts.ligand_receptor import run_lr_analysis

de_results = run_pseudobulk_de(
    adata,
    condition_key="condition",
    sample_key="sample_id",
    celltype_key="cell_type",
    reference="Healthy",
    layer="counts",          # critical if .X is log-normalized
)

pathway_results = run_pathway_analysis(adata, de_results, species="human")

lr_results = run_lr_analysis(
    adata,
    celltype_key="cell_type",
    condition_key="condition",
    max_celltypes=20,
    max_cells_per_type=2000,
    n_perms=100,
)
```

GSEA tables report all pathways with FDR < 0.25 (standard for exploration). Target scoring uses FDR < 0.05 for the `pathway_score` contribution.

### Step 3 — Genetic evidence + Open Targets

```python
from scripts.genetic_evidence import collect_genetic_evidence, get_top_gwas_genes, assess_gwas_genes_in_adata
from scripts.query_opentargets import query_target_annotations

sig = get_disease_signature_genes(de_results, padj_threshold=0.05, log2fc_threshold=0.25)
candidates = list({g for genes in sig.values() for g in genes})[:200]

genetic = collect_genetic_evidence(
    candidates,
    disease_name="systemic sclerosis",
    include_genebass=True,
)
ot_annotations = query_target_annotations(candidates[:50])

# GWAS gene landscape: top GWAS hits → cell-type expression context.
# Separate from the DE-derived target list. Important for diseases with
# immune-fibroblast disconnect (e.g., SSc: GWAS hits are immune genes like IRF5
# and STAT4 while DE hits are fibroblast genes).
gwas_genes = get_top_gwas_genes("systemic sclerosis", n=20)
gwas_context = assess_gwas_genes_in_adata(adata, gwas_genes, de_results=de_results)
```

### Step 4 — Target scoring

```python
from scripts.target_scoring import score_targets_simple
scores = score_targets_simple({
    "de": de_results,
    "pathway": pathway_results,
    "lr": lr_results,
    "genetic": genetic,
    # optional: "ot_annotations": ot_annotations to score every target (default: top 20)
})
```

Use `score_targets_simple`, **not** a custom scorer. It handles the adaptive reweighting, convergence bonus, cross-compartment L–R bridging, and NES-weighted pathway scoring. Custom rollups miss those and produce invalid priority tiers.

### Step 5 — Plots and export

```python
from scripts.generate_visualizations import generate_all_plots
from scripts.export_results import export_all

generate_all_plots(
    adata, de_results, pathway_results, lr_results,
    genetic, scores,
    output_dir="results",
    gwas_context_df=gwas_context,
)
export_all(adata, de_results, pathway_results, lr_results,
            genetic, scores, output_dir="results")
```

Expect: `"All plots generated successfully! N visualizations saved"` and `"=== Export Complete ==="`.

The PDF report should include **two** target sections:

1. **Multi-omics ranked targets** — DE-derived, scored across all dimensions.
2. **GWAS gene landscape** — top genetic hits mapped to cell types, showing which GWAS genes are expressed where and whether they're DE. Bridges the immune–fibroblast disconnect in many autoimmune diseases.

## Target scoring methodology

| Component                  | Weight | Description                                                                |
| -------------------------- | ------ | -------------------------------------------------------------------------- |
| Differential expression    | 0.20   | `-log10(padj)` × `|log2FC|`, with multi-cell-type DE bonus.                |
| Pathway centrality         | 0.15   | Disease-relevant enriched pathways containing the gene (FDR < 0.05).       |
| L–R involvement            | 0.15   | Consensus rank in disease-specific interactions.                           |
| Cell-type specificity      | 0.10   | Tau-like specificity of disease effect in disease-relevant cell types.     |
| Genetic evidence           | 0.25   | Open Targets GWAS/ClinVar (primary) + GeneBass + TWAS + eQTL + L2G.        |
| Druggability               | 0.15   | Open Targets tractability + known drugs + genetic constraint.              |

**Convergence bonus (×1.2):** targets with both genetic AND transcriptomic evidence.

**Priority tiers:** HIGH ≥ 0.55, MEDIUM 0.35–0.55, LOW < 0.35.

**Adaptive reweighting:** when L–R or genetic evidence is unavailable, those weights are redistributed to remaining components so weights still sum to 1.

See `references/target_scoring_methodology.md` for the full derivation.

## When Scripts Fail

In order, document the level used:

1. **Fix and retry (90%):** install the missing package (`pip install liana decoupler`).
2. **Modify the script in place (5%):** edit, comment, re-run.
3. **Use the script as reference (4%):** read it, write a one-off inline cell, cite the source.
4. **Write from scratch (1%):** only when the algorithm doesn't fit. Justify in the report.

Never skip past (1) and write inline DE / pathway / L–R / scoring code.

## Common Issues

| Issue                                                  | Likely cause                                                       | Fix                                                                                          |
| ------------------------------------------------------ | ------------------------------------------------------------------ | -------------------------------------------------------------------------------------------- |
| `ImportError: No module named 'liana'`                 | Not installed                                                      | `pip install liana`                                                                          |
| `ImportError: No module named 'decoupler'`             | Not installed                                                      | `pip install decoupler`                                                                      |
| Pseudobulk DE blocked: N=1                             | Single sample per condition                                        | Need ≥ 2 replicates. Fallback to cell-level Wilcoxon (exploratory) clearly labelled.         |
| DESeq2 degenerate results (all `padj = 1.0`)           | Too few pseudobulk replicates for that cell type                   | Script auto-falls back to Wilcoxon; GSEA quality gate skips that cell type                   |
| GSEA skipped for a cell type                           | 0 significant DEGs from DE                                         | Expected behavior — running GSEA on failed DE produces artifacts                              |
| LIANA takes > 15 min                                   | Large dataset, many cell types                                     | Normal; partial results saved per cell type. Lower `n_perms` for prototyping                  |
| TWAS Atlas timeout                                     | API issues                                                         | Built-in retry with backoff. Falls back to other genetic evidence sources                    |
| Open Targets rate limit                                | Too many gene queries too fast                                     | Built-in 0.5 s delay between requests; if persistent, reduce candidate gene count             |
| `Cannot resolve gene symbol → Ensembl ID`              | Outdated or non-canonical symbol                                   | Verify with `mygene.info`; fall back to Ensembl ID input                                     |
| No significant L–R interactions                        | Too few cell types or cells per cell type                          | Need ≥ 3 cell types and ≥ 10 cells per type; L–R weight redistributed in scoring             |
| SVG export failed                                      | Missing `svglite` / `cairocffi`                                    | Normal; PNG always generated                                                                  |
| `adata.X` looks like log-normalized — pseudobulk fails | Passing log data to DESeq2                                         | Always pass `layer="counts"` to `run_pseudobulk_de`                                          |
| GWAS gene landscape empty                              | No matching disease in Open Targets, or mouse data                 | Verify disease name resolves to an EFO; genetics are human-only                              |
| Custom target ranking disagrees with `ranked_targets.csv` | You wrote your own scorer                                       | Always use `score_targets_simple`; custom ones miss the adaptive reweighting                  |
| Out of memory during DE                                | All cells loaded at once                                           | Subsample within samples to 5000 cells per cell type per condition before DE                  |

## Best practices

- **Always pass `layer="counts"`** to `run_pseudobulk_de` if `adata.X` holds log-normalized values. The function detects most cases but be explicit.
- **Use all available samples; subsample cells, never samples.** Pseudobulk power depends on biological replicates.
- **Two target sections in the report.** Multi-omics-ranked targets (DE-driven) AND GWAS gene landscape (genetics-driven). For many autoimmune diseases, these are different gene sets in different cell types — both are real biology.
- **Validate top targets with literature.** A single composite score is a hypothesis generator, not a verdict.
- **Save `adata_processed.h5ad` immediately after loading.** It's the checkpoint for everything downstream.

## Suggested Next Steps

1. **`genetic-target-hypothesis`** — deep-dive on top-scored targets with the full genetic characterization (LoF/missense burden, drug repurposing, conditional analysis).
2. **`scrna-trajectory-inference`** — trace disease progression in key cell types (fibroblast activation, T cell exhaustion).
3. **`grn-pyscenic`** — identify transcription factor regulators of the disease program in the relevant cell types.
4. **`literature-preclinical`** — pull published evidence for top targets to validate the prioritization.
5. **`cell-cell-communication`** — for diseases where intercellular signaling dominates, run a deeper L–R analysis (CellChat, NicheNet).

## Related Skills

- **Upstream (preprocessing):** `scrnaseq-scanpy-core-analysis`.
- **Adjacent:** `genetic-target-hypothesis` (genetics-first), `cell-cell-communication` (deeper L–R), `functional-enrichment-from-degs` (R/clusterProfiler alternative).
- **Downstream:** `grn-pyscenic`, `scrna-trajectory-inference`, `literature-preclinical`, `lasso-biomarker-panel`.

## References

Files under `references/`:

- `workflow-details.md` — fully expanded code per phase.
- `common-patterns.md` — copy-paste recipes (full pipeline, transcriptomics-only, custom disease).
- `ssc_biology.md` — systemic sclerosis-specific context (cell types, pathways, known drugs).
- `target_scoring_methodology.md` — composite score derivation, weighting, convergence bonus.
- `genetic_evidence_guide.md` — Open Targets, GeneBass, TWAS Atlas, eQTL Catalogue, L2G interpretation.
- `dataset_guide.md` — GSE195452 layout, metadata fields, subsetting recipes.
- `liana_methods.md` — LIANA scoring methods (NATMI, SingleCellSignalR, CellPhoneDB, etc.) and consensus rank.

Primary citations:

1. Wolf FA, Angerer P, Theis FJ. *SCANPY: large-scale single-cell gene expression data analysis.* Genome Biol 19:15 (2018).
2. Muzellec B, Telenczuk M, Cabeli V, Andreux M. *PyDESeq2: a Python package for bulk RNA-seq differential expression analysis.* Bioinformatics 39:btad547 (2023).
3. Dimitrov D, Türei D, Garrido-Rodriguez M, et al. *Comparison of methods and resources for cell–cell communication inference (LIANA).* Nat Commun 13:3224 (2022).
4. Badia-i-Mompel P, Vélez Santiago J, Braunger J, et al. *decoupleR: ensemble of computational methods to infer biological activities.* Bioinformatics Adv. 2:vbac016 (2022).
5. Karczewski KJ, Solomonson M, Chao KR, et al. *Systematic single-variant and gene-based association testing of 3,700 phenotypes in 281,852 UK Biobank exomes (GeneBass).* Cell Genomics 2:100168 (2022).
6. Ochoa D, Hercules A, Carmona M, et al. *The next-generation Open Targets Platform.* Nucleic Acids Res 51:D1302–D1310 (2023).
7. Mountjoy E, Schmidt EM, Carmona M, et al. *An open approach to systematically prioritize causal variants and genes at all GWAS loci (locus-to-gene).* Nat Genet 53:1527–1533 (2021).
8. Subramanian A, Tamayo P, Mootha VK, et al. *Gene set enrichment analysis: a knowledge-based approach.* PNAS 102:15545–15550 (2005).
9. GSE195452 — SSc skin biopsies (Tabib T, et al. *Single-cell analysis identifies hyperactivated fibroblast-myeloid niches in scleroderma skin.* JCI Insight, 2023).
