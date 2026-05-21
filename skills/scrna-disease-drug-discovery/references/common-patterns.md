# Common Patterns

Copy-paste recipes for typical use cases.

## Pattern 1: full pipeline on the demo

```python
from scripts.load_data import load_demo_ssc_data
from scripts.pseudobulk_de import run_pseudobulk_de, get_disease_signature_genes
from scripts.pathway_enrichment import run_pathway_analysis
from scripts.ligand_receptor import run_lr_analysis
from scripts.genetic_evidence import collect_genetic_evidence, get_top_gwas_genes, assess_gwas_genes_in_adata
from scripts.target_scoring import score_targets_simple
from scripts.generate_visualizations import generate_all_plots
from scripts.export_results import export_all

adata = load_demo_ssc_data()
de = run_pseudobulk_de(adata, reference="Healthy", layer="counts")
pw = run_pathway_analysis(adata, de)
lr = run_lr_analysis(adata)

sig = get_disease_signature_genes(de)
candidates = list({g for genes in sig.values() for g in genes})[:200]
genetic = collect_genetic_evidence(candidates, "systemic sclerosis")
gwas_genes = get_top_gwas_genes("systemic sclerosis", n=20)
gwas_context = assess_gwas_genes_in_adata(adata, gwas_genes, de_results=de)

scores = score_targets_simple({"de": de, "pathway": pw, "lr": lr, "genetic": genetic})
generate_all_plots(adata, de, pw, lr, genetic, scores,
                    gwas_context_df=gwas_context, output_dir="results")
export_all(adata, de, pw, lr, genetic, scores, output_dir="results")
```

## Pattern 2: bring-your-own annotated data

```python
from scripts.load_data import load_annotated_h5ad
adata = load_annotated_h5ad(
    "data/disease_atlas.h5ad",
    celltype_key="annotation",       # custom column name
    condition_key="diagnosis",
    sample_key="patient_id",
)
# Then the same steps as Pattern 1, with `reference="control"` etc.
```

## Pattern 3: transcriptomics-only (no APIs)

```python
from scripts.target_scoring import score_targets_simple
scores = score_targets_simple({
    "de": de_results,
    "pathway": pathway_results,
    "lr": lr_results,
    # no `genetic` key — adaptive reweighting handles it
})
```

Use this when working offline, when the disease has no GWAS evidence, or when you've already collected genetic evidence elsewhere.

## Pattern 4: custom disease keyword

```python
from scripts.genetic_evidence import collect_genetic_evidence

genetic = collect_genetic_evidence(
    candidates,
    disease_name="ulcerative colitis",   # change here
    include_genebass=True,
)
gwas_genes = get_top_gwas_genes("ulcerative colitis", n=20)
```

Open Targets resolves the disease name to an EFO ID; verify the resolution looks right in the log.

## Pattern 5: scale down for prototyping

```python
lr = run_lr_analysis(
    adata,
    max_celltypes=10,
    max_cells_per_type=500,
    n_perms=50,                  # publication: 1000
)
```

LIANA is the rate-limiting step. For a quick sanity check, ratchet the parameters back; bump them up for the final run.

## Pattern 6: re-derive targets after a kernel crash

```python
# Disk holds: results/adata_processed.h5ad and partial CSVs.
import scanpy as sc
import pandas as pd
from pathlib import Path

adata = sc.read_h5ad("results/adata_processed.h5ad")

de = {}
for csv in Path("results").glob("de_results_*.csv"):
    ct = csv.stem.replace("de_results_", "").replace("_", " ")
    de[ct] = pd.read_csv(csv)

# Re-run only the missing steps. The h5ad is the checkpoint.
```

## Pattern 7: customise weights

```python
from scripts.target_scoring import score_targets

scores = score_targets(
    de_results=de, pathway_results=pw, lr_results=lr,
    genetic_results=genetic, ot_annotations=ot,
    weights={
        "de": 0.25, "pathway": 0.10, "lr": 0.10,
        "celltype_specificity": 0.05,
        "genetic": 0.35, "druggability": 0.15,
    },
)
```

Make the change explicit in the report — composite scores are not comparable across different weight schemes.
