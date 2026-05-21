# Workflow Details

Expanded code per phase. The scripts under `scripts/` are the canonical entry points.

## Phase 1: load and validate

```python
# Option A — bundled demo
from scripts.load_data import load_demo_ssc_data
adata = load_demo_ssc_data()

# Option B — annotated user .h5ad
from scripts.load_data import load_annotated_h5ad
adata = load_annotated_h5ad(
    "path/to/adata.h5ad",
    celltype_key="cell_type",
    condition_key="condition",
    sample_key="sample_id",
)

# Option C — raw data (preprocesses internally)
from scripts.load_data import load_raw_data
from scripts.preprocess import run_preprocessing_pipeline
adata = load_raw_data("path/to/data")
adata = run_preprocessing_pipeline(adata, species="human")

# Checkpoint
adata.write_h5ad("results/adata_processed.h5ad")
```

`load_annotated_h5ad` runs the validation:

- ≥ 3 cell types.
- ≥ 10 cells per cell type.
- 2 conditions.
- ≥ 2 samples per condition.

If validation fails, fix the metadata before continuing — every downstream step assumes it.

## Phase 2: differential expression

```python
from scripts.pseudobulk_de import run_pseudobulk_de, get_disease_signature_genes

de_results = run_pseudobulk_de(
    adata,
    condition_key="condition",
    sample_key="sample_id",
    celltype_key="cell_type",
    reference="Healthy",
    layer="counts",
    min_cells=10,
    min_samples=2,
)
```

Critical defaults:

- **Use all available samples; subsample cells within samples** if memory tight.
- **`layer="counts"`** is mandatory if `adata.X` is log-normalized. DESeq2 needs raw counts.
- **DESeq2 fallback to Wilcoxon** when a cell type has too few pseudobulk replicates. The script logs the choice.

Output: dict of `{cell_type: DataFrame}` with columns `gene`, `log2FoldChange`, `pvalue`, `padj`, `baseMean`, `n_samples`.

```python
sig = get_disease_signature_genes(
    de_results,
    padj_threshold=0.05,
    log2fc_threshold=0.25,
)
candidates = list({g for genes in sig.values() for g in genes})[:200]
```

## Phase 3: pathway enrichment

```python
from scripts.pathway_enrichment import run_pathway_analysis

pathway_results = run_pathway_analysis(
    adata, de_results,
    species="human",
    gsea_libs=("KEGG_2021_Human", "Reactome_2022", "GO_Biological_Process_2023"),
    fdr_threshold_report=0.25,    # standard GSEA exploration threshold
)
```

- **GSEA** via `gseapy.prerank` with ranking metric = sign(log2FC) × −log10(padj).
- **decoupler** for pathway activity at the cell level (PROGENy, DoRothEA, etc.).
- **Quality gate**: skips cell types where DE failed (no significant DEGs).

## Phase 4: ligand–receptor

```python
from scripts.ligand_receptor import run_lr_analysis

lr_results = run_lr_analysis(
    adata,
    celltype_key="cell_type",
    condition_key="condition",
    max_celltypes=20,
    max_cells_per_type=2000,
    n_perms=100,
)
```

Defaults are tuned for ~ 5–10 min runtime on the demo. For publication-quality, bump `n_perms` to 1000 and don't subsample. See `liana_methods.md`.

Outputs:

- `lr_results["all"]`: all interactions with method scores and consensus rank.
- `lr_results["disease_specific"]`: interactions enriched in the disease condition.
- `lr_results["network_summary"]`: per-cell-type sender/receiver counts.

## Phase 5: genetic evidence

```python
from scripts.genetic_evidence import collect_genetic_evidence, get_top_gwas_genes, assess_gwas_genes_in_adata

genetic = collect_genetic_evidence(
    candidates,
    disease_name="systemic sclerosis",
    include_genebass=True,
)

# Separate GWAS-first analysis: top genetic hits → cell-type context.
gwas_genes = get_top_gwas_genes("systemic sclerosis", n=20)
gwas_context = assess_gwas_genes_in_adata(adata, gwas_genes, de_results=de_results)
```

Sources, in order of weight:

1. **Open Targets** GWAS / ClinVar / gene burden (primary).
2. **GeneBass** UKB rare-variant burden (when UKB has the phenotype).
3. **TWAS Atlas** (supplementary; tissue-aware).
4. **eQTL Catalogue** (supplementary; tissue-aware).
5. **Open Targets L2G** (locus-to-gene mapping; supplementary).

The GWAS gene landscape is a separate analysis — it maps known GWAS hits to cell-type expression. For diseases with an immune–stromal disconnect (most autoimmune), GWAS targets (often immune genes) and DE targets (often stromal) are different gene sets in different cell types.

## Phase 6: Open Targets target annotations

```python
from scripts.query_opentargets import query_target_annotations
ot_annotations = query_target_annotations(candidates[:50])
```

Returns per-gene: tractability scores, known drugs (with phase), genetic constraint (LOEUF), safety liabilities.

## Phase 7: scoring

```python
from scripts.target_scoring import score_targets_simple

scores = score_targets_simple({
    "de": de_results,
    "pathway": pathway_results,
    "lr": lr_results,
    "genetic": genetic,
    "ot_annotations": ot_annotations,    # optional; if absent, auto-queries top 20
})
```

Use `score_targets_simple` — never roll your own. It applies:

- Per-gene component scores (DE, pathway, L–R, cell-type specificity, genetic, druggability).
- Adaptive reweighting when components are unavailable.
- 1.2× convergence bonus when both genetic AND transcriptomic evidence are present.
- Cross-compartment L–R bridging (e.g., immune–fibroblast interactions for SSc).
- NES-weighted pathway scoring.

Output `ranked_targets.csv` columns: gene, all component scores, composite, priority tier, convergence flag.

## Phase 8: visualization and export

```python
from scripts.generate_visualizations import generate_all_plots
from scripts.export_results import export_all

generate_all_plots(
    adata, de_results, pathway_results, lr_results,
    genetic, scores,
    output_dir="results",
    gwas_context_df=gwas_context,
)

export_all(
    adata, de_results, pathway_results, lr_results,
    genetic, scores,
    output_dir="results",
)
```

`generate_all_plots` produces 11 standard visualizations including the GWAS gene landscape. `export_all` writes every CSV, JSON, h5ad, and the analysis manifest.
