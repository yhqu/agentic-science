---
id: "skill_ebb2c1a619f446e898f9e732d77a38fb"
name: "grn-pyscenic"
display-name: "Gene Regulatory Network Inference (pySCENIC)"
short-description: "Infer transcription-factor regulons and per-cell TF activity from single-cell RNA-seq using pySCENIC (GRNBoost2 + cisTarget + AUCell). Use when you have ≥500 cells of scRNA-seq, want de-novo TF→target relationships supported by motif evidence, and have 16GB+ RAM and a few hours of runtime."
category: "transcriptomics"
keywords: "pyscenic, scenic, grn, gene regulatory network, transcription factor, regulon, cistarget, aucell, grnboost2, single-cell"
version: "1.0"
last-updated: "2026-05-20"
---

# Gene Regulatory Network Inference (pySCENIC)

pySCENIC infers transcription-factor regulons from single-cell RNA-seq in three stages: GRNBoost2 finds co-expressed TF→target candidates, cisTarget prunes those candidates by motif enrichment in cis-regulatory regions, and AUCell scores each cell for each regulon. The result is a set of motif-supported TF→target sets plus a cells × regulons activity matrix you can integrate into your existing scRNA-seq workflow.

## When to Use This Skill

Use when:
- You have **≥500 cells** of scRNA-seq (1,000+ preferred) and want **de-novo TF-target inference** anchored in motif evidence
- You want **per-cell TF activity** to characterize regulatory programs at single-cell resolution
- You are looking for **cell-type-specific regulons** or comparing regulons across conditions
- You have **16GB+ RAM** and tolerate a few hours of runtime
- Reference databases for your species are available from the Aerts lab (human, mouse, fly are well supported)

Do not use when:
- You have **bulk RNA-seq** — pySCENIC needs per-cell co-expression structure; use functional enrichment, ChEA / DoRothEA, or curated-network TF activity instead
- You only need **TF activity from DE results** — DoRothEA or decoupleR's curated-network approach is faster and works on bulk data
- You have **<500 cells** — GRN inference is unstable at that scale
- You need to be done in 30 minutes — pySCENIC takes hours on a real dataset
- Your species has **no motif database** — building one yourself is a separate, large project

## Quick Start

```python
from scripts.load_example_data import load_pbmc3k_example
from scripts.run_grn_workflow import run_complete_grn_workflow
from scripts.integrate_with_adata import integrate_with_adata
from scripts.plot_regulon_visualizations import generate_all_visualizations
from scripts.export_all import export_all

adata, ex_matrix = load_pbmc3k_example(preprocess=True, subsample=500)

results = run_complete_grn_workflow(
    ex_matrix=ex_matrix,
    tf_list_file="pyscenic_databases/allTFs_hg38.txt",
    database_glob="pyscenic_databases/*.feather",
    motif_annotations_file="pyscenic_databases/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl",
    output_dir="scenic_results",
    n_workers=4,
)

adata = integrate_with_adata(adata, results["auc_matrix"], results["regulons"])
generate_all_visualizations(results["auc_matrix"], results["regulons"], adata,
                             output_dir="scenic_results/plots")
export_all(results["regulons"], results["auc_matrix"], results["auc_summary"],
           results["adjacencies"], output_dir="scenic_results")
```

Expected runtime on PBMC 3k subsampled to 500 cells: **10–15 minutes** end-to-end (databases must be downloaded once, ~2 GB).

## Installation

```bash
pip install pyscenic scanpy pandas numpy loompy networkx seaborn matplotlib reportlab
# pySCENIC pulls in arboreto (GRNBoost2) and ctxcore (cisTarget) automatically
```

| Package | Version | License | Commercial use | Install |
|---|---|---|---|---|
| pyscenic | >=0.12.1 | GPL-3.0 | yes (comply with GPL) | `pip install pyscenic` |
| arboreto | >=0.1.6 | BSD-3 | yes | bundled with pyscenic |
| ctxcore | >=0.2.0 | GPL-3.0 | yes (comply with GPL) | bundled with pyscenic |
| scanpy | >=1.9 | BSD-3 | yes | `pip install scanpy` |
| loompy | >=3.0 | BSD-3 | yes | `pip install loompy` |
| networkx | >=2.6 | BSD-3 | yes | `pip install networkx` |
| matplotlib | >=3.4 | PSF | yes | `pip install matplotlib` |
| seaborn | >=0.11 | BSD-3 | yes | `pip install seaborn` |
| reportlab | >=3.6 | BSD | yes | `pip install reportlab` (optional) |

Known version pinning issues (see Common Issues):
- pySCENIC 0.12.1 requires NumPy 1.20–1.23 (`np.object` was removed in 1.24)
- pySCENIC 0.12.1 needs Dask 2023.5.0 (later Dask removed APIs it depends on)

### Reference databases

Download from https://resources.aertslab.org/cistarget/ — three files per species:

```bash
# human (hg38) — example
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
wget https://resources.aertslab.org/cistarget/tf_lists/allTFs_hg38.txt
```

For mouse, fly, and other species see `references/database_downloads.md`.

## Inputs

Required:
- **Expression matrix** — one of:
  - AnnData (`.h5ad`) with raw or log-normalized counts
  - Loom file (`.loom`)
  - CSV/TSV in genes × cells orientation
- **Motif ranking database** (`.feather`) — species-specific, ~1–2 GB
- **Motif annotation file** (`.tbl`) — maps motifs to TFs
- **TF list** (text, one symbol per line) — species-specific

Data requirements:
- ≥500 cells (1,000+ for robust GRNs)
- ≥2,000 expressed genes
- Gene symbols matching the database (HGNC for human, MGI for mouse, etc.)
- Apply standard scRNA-seq QC before running

Resource requirements:
- 16 GB+ RAM
- Several hours runtime; scale roughly linearly with cells × genes
- SSD recommended for database I/O

## Outputs

Per-stage CSVs:
- **`adjacencies.csv`** — TF-target importance from GRNBoost2 (pre-pruning)
- **`regulons.csv`** — final TF → target sets after cisTarget motif pruning
- **`aucell_matrix.csv`** — cells × regulons activity scores (0–1, normalized AUC)
- **`aucell_summary.csv`** — per-regulon statistics (size, mean activity, variance)
- **`scenic_regulon_summary.csv`** — combined regulon-level table

Pickled objects (for downstream Python work):
- **`regulons.pkl`** — list of `pyscenic.utils.Regulon` objects
- **`auc_matrix.pkl`** — cells × regulons activity DataFrame

Integrated and visualised:
- **`adata_with_scenic.h5ad`** — AnnData with regulon activity in `obsm["X_aucell"]`
- **`regulon_heatmap.{png,svg}`** — top regulons by variance
- **`regulon_network.{png,svg}`** — TF-target network
- **`scenic_report.md`** — plain-text summary
- **`scenic_analysis_report.pdf`** — bundled report (requires reportlab)

Downstream consumers: **scrnaseq-scanpy-core-analysis** (cluster on regulon activity), **functional-enrichment-from-degs** (enrich regulon target lists), **upstream-regulator-analysis** (compare data-driven regulons to literature TFs).

## Clarification Questions

⚠️ **CRITICAL: ASK THIS FIRST**

1. **Do you want to test with the PBMC 3k example or analyze your own data?** Example uses ~500 cells subsampled from PBMC3k, runtime ~10–15 minutes. Otherwise proceed.
2. **Species?** Human (hg38), mouse (mm10), fly, zebrafish — determines which databases to download. If your species is unsupported by Aerts-lab databases, this pipeline does not apply.
3. **Dataset size?** 500–2k cells: minimum viable, ~1–2 h. 2k–10k: comfortable, ~2–3 h. 10k+: consider subsampling. Filter to top 2k–5k variable genes to control runtime.
4. **Do you already have the cisTarget databases downloaded?** If not, plan ~2–3 GB of download up front. The TF list, motif rankings, and motif annotations are all required.
5. **What is the final question?** (a) Discover TF-target relationships; (b) compute per-cell TF activity; (c) compare regulons across conditions; (d) trajectory analysis with TFs. The answer drives the downstream visualizations.

## Standard Workflow

1. **Load and validate expression data** with `load_expression_data()`. The function accepts h5ad, loom, or CSV and returns both an AnnData (for integration later) and a genes × cells matrix (for pySCENIC).
2. **Run the full SCENIC pipeline** with `run_complete_grn_workflow()`. Internally:
   1. GRNBoost2 — co-expression TF→target inference (random-forest-based)
   2. cisTarget — prune target sets by motif enrichment within ±10 kb of each gene's TSS
   3. AUCell — rank each cell's transcriptome and score each regulon by area under the recovery curve
3. **Integrate AUCell into the AnnData** via `integrate_with_adata()`. Puts the activity matrix in `adata.obsm["X_aucell"]` and individual top regulons in `adata.obs`.
4. **Visualize** with `generate_all_visualizations()`: top-N regulon heatmap, TF-target network plot, per-regulon activity UMAPs.
5. **Export** with `export_all()`: writes CSVs, pickles, the AnnData, the markdown report, and (if reportlab is installed) the PDF.

All four scripts compose; pass the dict returned by `run_complete_grn_workflow` into the next call. The `n_workers` parameter on GRNBoost2 is the largest performance dial — set to 4–8 on a workstation, more if you have it.

## When Scripts Fail

1. **Fix obvious causes (90%)**: missing packages, NumPy/Dask version mismatch (see Common Issues), wrong file paths, gene-symbol mismatch with database.
2. **Modify the script (5%)**: increase `--rank_threshold` in cisTarget if no regulons survive pruning; change `min_genes_per_regulon` in AUCell to allow smaller regulons.
3. **Reference and adapt (4%)**: read `references/cli_walkthrough.md` for the underlying `pyscenic` CLI commands; some HPC schedulers prefer running each stage as a separate job.
4. **From scratch (1%)**: very rare — usually means you need to handle a non-standard motif database or a species not covered by Aerts-lab resources.

## Decision Points

Variable-gene filter:
- Default: top 2,000 highly-variable genes via Scanpy. Reduces GRNBoost2 runtime by 5–10×.
- Increase to 5,000 if you have RAM and want more sensitivity for low-abundance TF targets.

`n_workers` (GRNBoost2 parallelism):
- 4 is a reasonable default on a 4-core workstation
- 8–16 on a server
- Memory scales roughly with workers — back off if you OOM

Cell subsampling:
- Above 10k cells the pipeline gets slow without proportional accuracy gain
- Subsample stratified by cluster (preserves rare populations)

Regulon-size threshold:
- AUCell default `min_genes_per_regulon=20`: drops tiny regulons that score every cell similarly
- Lower to 10 if you are missing known regulators
- Raise to 30 for more confidence at the cost of recall

cisTarget thresholds:
- `--rank_threshold=5000` (default) — top 5000-ranked genes per motif used as cis-targets
- Lower (3000) for stricter regulons, fewer surviving targets
- Higher (7500) for broader regulons; more recall but noisier

## Common Issues

| Symptom | Cause | Resolution |
|---|---|---|
| `AttributeError: module 'numpy' has no attribute 'object'` | NumPy ≥1.24 removed `np.object` | Pin: `pip install 'numpy<1.24.0'` |
| `TypeError: Must supply at least one delayed object` | Dask API mismatch with pyscenic 0.12.1 | `pip install 'dask[complete]==2023.5.0' 'distributed==2023.5.0'` and uninstall `dask-expr` if installed |
| OOM during GRNBoost2 | Too many cells × genes for available RAM | Filter to top 2k variable genes; subsample to 5k–10k cells; reduce `n_workers` |
| No regulons survive cisTarget | TF symbols don't match the database; or thresholds too strict | Check `allTFs_hg38.txt` vs `adata.var_names`; verify human vs mouse; loosen `--rank_threshold` to 7500 |
| Slow GRNBoost2 (>4 h) | Single-threaded, too many genes | Set `n_workers=8`; filter to highly-variable genes only |
| AUCell scores are uniformly low | Regulons too small, or input not normalised | Verify expression matrix is library-normalised + log1p; lower `min_genes_per_regulon` to 10 |
| `Database not found` / `cannot read feather` | Wrong path or corrupted download | Re-download from Aerts-lab; verify file size (~1–2 GB) and feather v2 format |
| Cells dropped silently between steps | Cell-barcode mismatch between loom and AnnData | Use one source consistently; `load_expression_data` enforces matching IDs |
| AUCell matrix is empty / all zeros | Gene symbols in regulons don't match `ex_matrix` symbols | Synonyms / aliases: re-run with the same nomenclature throughout the pipeline |
| Loom file fails to load | loompy version mismatch | `pip install 'loompy>=3.0'`; rewrite the loom via the included helper |
| `pyscenic ctx`: motif annotations missing | The `.tbl` file path is wrong | Download `motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl` and use absolute path |
| SVG export fails | Matplotlib SVG backend missing | Benign — PNG is always saved as fallback |

See `references/troubleshooting.md` for diagnostics with full code snippets.

## Best Practices

- **Filter to variable genes.** Running pySCENIC on all 20k+ genes wastes hours without improving regulons. Top 2k–5k is the sweet spot.
- **Use raw or log-normalized counts**, not z-scored or scaled. AUCell relies on within-cell gene ranks.
- **Subsample large datasets.** Above ~10k cells, gains diminish; stratified subsampling preserves rare populations.
- **Run GRNBoost2 with a fixed seed** if you need reproducibility — it is random-forest-based and otherwise drifts run to run.
- **Inspect regulon sizes** before interpretation. Regulons with <10 targets are noise; >300 targets often indicate weak motif pruning.
- **Cross-check against literature.** A "novel" regulon driven by a poorly characterized TF needs more scrutiny than one centered on a well-known regulator.
- **Save the intermediate adjacencies** — re-running cisTarget with looser thresholds is fast if you keep `adjacencies.csv` around.

## Suggested Next Steps

- **scrnaseq-scanpy-core-analysis** — re-cluster cells using `adata.obsm["X_aucell"]` instead of expression PCs to find regulatory-program-defined subpopulations
- **functional-enrichment-from-degs** — enrich the target gene list of each top regulon against pathways / GO
- **upstream-regulator-analysis** — compare your data-driven regulons against curated TF networks (DoRothEA, decoupleR) for cross-validation
- **scrna-trajectory-inference** — compute regulon activity along a pseudotime to find TFs whose activity tracks state transitions
- **bulk-omics-clustering** — cluster cells or pseudobulks by regulon activity to find regulatory archetypes

## Related Skills

- **scrnaseq-scanpy-core-analysis** — produces the AnnData this skill consumes
- **upstream-regulator-analysis** — alternative TF inference from DE genes; complementary to SCENIC
- **functional-enrichment-from-degs** — enriches regulon target lists
- **coexpression-network** — for bulk data where pySCENIC is not appropriate

## References

Files under `references/`:
- `cli_walkthrough.md` — every step of the pySCENIC pipeline expressed as the standalone `pyscenic grn / ctx / aucell` commands
- `database_downloads.md` — direct URLs and exact filenames for hg38, mm10, dm6, danRer11

Primary citations:
- Aibar S, et al. (2017) SCENIC: single-cell regulatory network inference and clustering. *Nature Methods* 14(11):1083–1086.
- Van de Sande B, et al. (2020) A scalable SCENIC workflow for single-cell gene regulatory network analysis. *Nature Protocols* 15:2247–2276.
- Huynh-Thu VA, et al. (2010) Inferring regulatory networks from expression data using tree-based methods. *PLoS ONE* 5(9):e12776. (GRNBoost2 predecessor GENIE3)
- Moerman T, et al. (2019) GRNBoost2 and Arboreto: efficient and scalable inference of gene regulatory networks. *Bioinformatics* 35(12):2159–2161.

External resources:
- pySCENIC documentation: https://pyscenic.readthedocs.io/
- pySCENIC GitHub: https://github.com/aertslab/pySCENIC
- SCENIC resource portal: https://resources.aertslab.org/cistarget/
