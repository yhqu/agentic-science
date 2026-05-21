# pySCENIC CLI Walkthrough

The pySCENIC Python API is convenient, but on HPC schedulers running each
stage as a separate batch job via the `pyscenic` CLI is often more robust —
crash recovery, resource scoping, and resumability all get easier. This
document covers the three CLI subcommands and shows complete pipelines for
human and mouse.

---

## Three-Stage Pipeline

### 1. GRN inference (`pyscenic grn`)

Builds a TF → potential-target table by random-forest co-expression
(GRNBoost2).

```bash
pyscenic grn \
    expression_matrix.loom \
    allTFs_hg38.txt \
    -o adjacencies.csv \
    --num_workers 4 \
    --seed 777
```

Arguments:
- `expression_matrix.loom` — input matrix (cells × genes orientation in loom)
- `allTFs_hg38.txt` — text file with one TF symbol per line
- `-o adjacencies.csv` — output table with columns `TF`, `target`, `importance`
- `--num_workers N` — Dask workers; 4–8 is the sweet spot
- `--seed N` — required for run-to-run reproducibility (RF is stochastic)

Tips:
- Pre-filter to top 2k–5k variable genes — runtime scales with gene count
- 16 GB RAM is enough up to ~10k cells × 5k genes; double the memory if you push past that
- A 5k cell × 2k gene run takes 10–30 min with 4 workers

### 2. Regulon prediction (`pyscenic ctx`)

Prunes the adjacency table by checking whether each TF's motif is enriched in
the cis-regulatory regions of its candidate targets.

```bash
pyscenic ctx \
    adjacencies.csv \
    hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
    --annotations_fname motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
    --expression_mtx_fname expression_matrix.loom \
    --output regulons.csv \
    --num_workers 4
```

Arguments:
- `adjacencies.csv` — output of `pyscenic grn`
- One or more `*.feather` motif ranking databases
- `--annotations_fname` — motif-to-TF annotation table
- `--expression_mtx_fname` — original expression matrix (used to refine recovery)
- `--output` — regulons CSV (one row per TF with comma-separated targets)
- `--num_workers` — same as above
- `--rank_threshold N` — cis-target top-N rank cut, default 5000

Watch for:
- 30–120 min runtime depending on number of modules and motifs
- Memory peaks during database load (~8–16 GB for a large `.feather`)
- The motif annotation file must match the database (same release)

### 3. AUCell scoring (`pyscenic aucell`)

Scores each cell against each regulon by ranking that cell's transcriptome
and computing the area under the recovery curve.

```bash
pyscenic aucell \
    expression_matrix.loom \
    regulons.csv \
    --output aucell_matrix.csv \
    --num_workers 4
```

Output: cells × regulons matrix of AUC scores (0–1). 5–20 min for typical
datasets; the cheapest stage of the pipeline.

---

## Complete Human (hg38) Pipeline

```bash
EXPR="expression_matrix.loom"
TFS="allTFs_hg38.txt"
DB="hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
MOTIFS="motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"
WORKERS=4

pyscenic grn   "$EXPR" "$TFS"  -o adjacencies.csv  --num_workers $WORKERS --seed 777

pyscenic ctx   adjacencies.csv "$DB" \
    --annotations_fname "$MOTIFS" \
    --expression_mtx_fname "$EXPR" \
    --output regulons.csv \
    --num_workers $WORKERS

pyscenic aucell "$EXPR" regulons.csv \
    --output aucell_matrix.csv \
    --num_workers $WORKERS
```

## Complete Mouse (mm10) Pipeline

```bash
EXPR="expression_matrix.loom"
TFS="allTFs_mm10.txt"
DB="mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
MOTIFS="motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl"
WORKERS=4

pyscenic grn "$EXPR" "$TFS" -o adjacencies.csv --num_workers $WORKERS --seed 777
pyscenic ctx adjacencies.csv "$DB" --annotations_fname "$MOTIFS" \
    --expression_mtx_fname "$EXPR" --output regulons.csv --num_workers $WORKERS
pyscenic aucell "$EXPR" regulons.csv --output aucell_matrix.csv --num_workers $WORKERS
```

---

## CSV ↔ Loom Conversion

pySCENIC accepts CSV but loom is faster and more compact.

### CSV → Loom

```python
import loompy as lp
import pandas as pd

df = pd.read_csv("expression_matrix.csv", index_col=0)   # genes × cells
lp.create(
    "expression_matrix.loom",
    df.values,
    row_attrs={"Gene":   df.index.tolist()},
    col_attrs={"CellID": df.columns.tolist()},
)
```

### Loom → CSV

```python
import loompy as lp, pandas as pd

with lp.connect("expression_matrix.loom") as ds:
    df = pd.DataFrame(ds[:, :], index=ds.ra.Gene, columns=ds.ca.CellID)
df.to_csv("expression_matrix.csv")
```

---

## Performance Notes

| Stage | Memory | Runtime (10k cells × 2k genes, 4 workers) |
|---|---|---|
| GRNBoost2 | ~2–4 GB / 10k cells | 10–30 min |
| cisTarget | ~8–16 GB (database-dependent) | 30–120 min |
| AUCell | ~1–2 GB / 10k cells | 5–20 min |

Performance levers:
- **Gene filter first** (top 2k–5k variable) — biggest single win
- **Cell subsample** above 10k cells — saturates quickly
- **More workers** for GRNBoost2; cisTarget is single-process-bound
- **SSD for database** — random reads matter for cisTarget

---

## Troubleshooting

### `Database not found`

Confirm the absolute path to the `.feather` file, that it is not 0 bytes (a
common Aerts-lab download truncation), and that the file matches the species
of your `allTFs_*.txt` list.

### Out of memory

- Reduce gene count to top 2k variable
- Reduce cell count (subsample stratified by cluster)
- Reduce `--num_workers` (each worker holds a copy of the data)

### No regulons survive

- Verify gene-symbol nomenclature matches the database (HGNC for hg38;
  capitalization matters in `cisTarget`)
- Loosen `--rank_threshold` to 7500 (default 5000)
- Confirm input is library-normalized + log1p, not z-scored

### GRNBoost2 is slow

- Filter to top variable genes (`scanpy.pp.highly_variable_genes`)
- Increase `--num_workers`
- Use a smaller TF list (e.g. tissue-specific subset)

---

## References

- pySCENIC documentation: https://pyscenic.readthedocs.io/
- pySCENIC GitHub: https://github.com/aertslab/pySCENIC
- Van de Sande et al. (2020) *Nature Protocols* — the full protocol paper
- Aibar et al. (2017) *Nature Methods* — the original SCENIC paper
