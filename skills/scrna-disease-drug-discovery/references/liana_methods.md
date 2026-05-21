# LIANA Methods

LIANA (LIgand–receptor ANalysis frAmework) is a multi-method consensus tool for cell–cell communication inference. It runs several published L–R scoring methods and combines their rankings into a consensus.

## Methods covered

LIANA includes (selectively listed):

- **CellPhoneDB** — permutation test on mean expression of ligand and receptor in source / target cell pairs.
- **NATMI** — expression-magnitude based (mean expression product).
- **SingleCellSignalR** — regularized product with LR-database scoring.
- **CellChat-style** — mass-action scoring on permuted-null backgrounds.
- **iTALK** — Spearman / Pearson correlation of ligand and receptor in conditions.
- **Connectome** — weighted by expression and receptor specificity.
- **logFC method** — ranks by per-side log-fold change.

Each method has its own quirks. The consensus rank is more robust than any individual method.

## Outputs

`liana.mt.rank_aggregate(adata, groupby="cell_type")` populates `adata.uns["liana_res"]` with columns:

- `source`, `target` — sender and receiver cell types.
- `ligand_complex`, `receptor_complex` — molecule names.
- `lr_means`, `expr_prod` — magnitude scores.
- `magnitude_rank`, `specificity_rank` — per-method ranks.
- `consensus_rank` or `magnitude_rank` (recent versions) — the aggregated rank.

The skill's `get_consensus_ranking` reads whatever column the current LIANA version exposes.

## Choosing the consensus

- `magnitude_rank` — emphasises strongly expressed pairs.
- `specificity_rank` — emphasises pairs specific to a sender/receiver combination.

By default the skill uses `magnitude_rank` when available, falls back to `specificity_rank`, and finally to row index. Document which one the run used.

## Parameter notes

- `expr_prop=0.1` — minimum fraction of cells in a cell type that must express the ligand / receptor for the pair to be tested. 0.1 is standard.
- `n_perms=100` — permutation count for null distribution. Demo default; bump to 1000 for publication-quality runs.
- `resource_name="consensus"` — uses LIANA's internal aggregated LR database. Alternatives: `"baccin2019"`, `"cellphonedb"`, `"connectomeDB2020"`.

## Disease-specific interactions

The skill compares LIANA per-condition outputs and identifies interactions:

- Ranked in the top N of the disease condition AND
- Not in the top N of the control condition.

This identifies interactions newly active (or upregulated) in disease. Mention the top N (`top_k`, default 500) explicitly in methods.

## Failure modes

- **Memory issues** with many cell types × cells: subsample first (`max_cells_per_type=2000`, `max_celltypes=20` defaults).
- **Single cell type:** LIANA needs ≥ 2 cell types per condition.
- **No interactions returned:** check that the gene symbols match the resource database (HGNC for human).
- **`magnitude_rank` is all NaN:** version mismatch; the skill falls back to `specificity_rank` automatically.

## Citations

1. Dimitrov D, Türei D, Garrido-Rodriguez M, et al. *Comparison of methods and resources for cell–cell communication inference (LIANA).* Nat Commun 13:3224 (2022).
2. Efremova M, et al. *CellPhoneDB: inferring cell–cell communication from combined expression of multi-subunit ligand–receptor complexes.* Nat Protoc 15:1484–1506 (2020).
3. Hou R, Denisenko E, Ong HT, Ramilowski JA, Forrest ARR. *Predicting cell-to-cell communication networks using NATMI.* Nat Commun 11:5011 (2020).
4. Cabello-Aguilar S, Alame M, Kon-Sun-Tack F, et al. *SingleCellSignalR.* Nucleic Acids Res 48:e55 (2020).
5. Jin S, et al. *Inference and analysis of cell–cell communication using CellChat.* Nat Commun 12:1088 (2021).
