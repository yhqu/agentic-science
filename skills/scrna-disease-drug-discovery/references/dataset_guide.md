# Demo Dataset Guide

## GSE195452 — systemic sclerosis skin biopsies

The reference dataset for this skill. Full series at NCBI GEO `GSE195452`.

**Study:** Apostolidis SA, Stifano G, Tabib T, et al. *Single-cell analysis identifies hyperactivated fibroblast-myeloid niches in scleroderma skin.* JCI Insight (2023).

**Design:** 165 skin biopsies from systemic sclerosis (SSc) patients and healthy controls. Some patients have multiple anatomic sites (forearm, back) and timepoints.

**Layout (full series, ~ 277k cells):**

| Field         | Values                                              |
| ------------- | --------------------------------------------------- |
| `sample_id`   | One per biopsy                                      |
| `donor_id`    | One per patient                                     |
| `condition`   | `SSc` / `Healthy`                                   |
| `cell_type`   | Annotated by the authors; 12+ populations           |
| `biopsy_site` | Forearm, back, (some)                               |
| `subtype`     | dcSSc / lcSSc / Healthy                             |

**Cell type populations (approximate fractions):**

- T cells (~ 18%)
- Macrophages (~ 14%)
- Fibroblasts — multiple subsets including SFRP2+ activated (~ 22%)
- Endothelial (~ 10%)
- Keratinocytes (~ 15%)
- Smooth muscle (~ 5%)
- B cells, dendritic cells, mast cells, NK (each < 5%)

## Demo subset (portable)

The bundled demo (`load_demo_ssc_data`) uses a much smaller proxy dataset re-labelled with SSc-style metadata for portability. To run on the actual GSE195452 data:

1. Download from GEO: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE195452>.
2. Annotate metadata to match the canonical column names (`sample_id`, `condition`, `cell_type`).
3. Set `SSC_DEMO_PATH=/path/to/gse195452.h5ad` in the environment; `load_demo_ssc_data` will pick it up.
4. Alternatively, use `load_annotated_h5ad("/path/to/gse195452.h5ad", ...)`.

## Subsampling recipes

```python
# For prototyping — subsample cells WITHIN samples
import scanpy as sc
import numpy as np

target_per_celltype_per_condition = 2000
keep = []
rng = np.random.default_rng(42)
for ct in adata.obs["cell_type"].unique():
    for cond in adata.obs["condition"].unique():
        cells = adata.obs_names[
            (adata.obs["cell_type"] == ct) & (adata.obs["condition"] == cond)
        ]
        if len(cells) > target_per_celltype_per_condition:
            cells = rng.choice(cells, target_per_celltype_per_condition, replace=False)
        keep.extend(cells)
adata_sub = adata[keep, :].copy()
```

Critical: subsample CELLS within samples, not SAMPLES. Pseudobulk DE power depends on biological replicates.

## Metadata sanity checks

Before running the pipeline:

```python
assert adata.obs["cell_type"].nunique() >= 3, "Need ≥ 3 cell types"
assert adata.obs["condition"].nunique() == 2, "Need exactly 2 conditions"
assert (adata.obs.groupby("condition")["sample_id"].nunique() >= 2).all(), \
    "Need ≥ 2 samples per condition"

print(adata.obs.groupby(["condition", "cell_type"]).size().unstack(fill_value=0))
```

The last line prints a cell-counts table you should glance at — any cell type with < 10 cells in either condition will produce noise downstream.

## Alternative diseases

The pipeline generalises to any disease/control scRNA-seq with the required metadata columns. Worked examples:

- **Lupus** (Perez RK et al. *Single-cell RNA-seq reveals cell type–specific molecular and genetic associations to lupus.* Science 376:eabf1970, 2022).
- **Inflammatory bowel disease** (Smillie CS et al. Cell 178:714–730, 2019).
- **Atopic dermatitis** (Reynolds G et al. Science 371:eaba6500, 2021).
- **Idiopathic pulmonary fibrosis** (Adams TS et al. Sci Adv 6:eaba1983, 2020).

Pass the disease name to `collect_genetic_evidence` and Open Targets resolves the EFO.

## Citations

1. Apostolidis SA, et al. *Single-cell analysis identifies hyperactivated fibroblast-myeloid niches in scleroderma skin.* JCI Insight (2023).
2. Tabib T, Huang M, Morse N, et al. *Myofibroblast transcriptome indicates SFRP2hi fibroblast progenitors in systemic sclerosis skin.* Nat Commun 12:4384 (2021).
