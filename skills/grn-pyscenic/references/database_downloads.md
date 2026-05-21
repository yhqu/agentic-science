# cisTarget Database Downloads

pySCENIC needs three files to run, all distributed by the Aerts lab at
https://resources.aertslab.org/cistarget/:

1. **Motif ranking database** (`.feather`, ~0.4–1.2 GB) — gene-vs-motif
   ranking matrix
2. **Motif annotation table** (`.tbl`, ~15 MB) — maps each motif to one or
   more TFs
3. **TF list** (text, ~30–40 KB) — symbols that pySCENIC will consider as
   regulators

The files must match across species and genome build.

---

## Human (hg38)

10 kb upstream + 10 kb downstream of TSS (recommended default):

```bash
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl

wget https://resources.aertslab.org/cistarget/tf_lists/allTFs_hg38.txt
```

Promoter-focused alternative (500 bp upstream + 100 bp downstream — smaller,
faster, less sensitive to distal regulation):

```bash
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
```

---

## Mouse

### mm10

```bash
wget https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl

wget https://resources.aertslab.org/cistarget/tf_lists/allTFs_mm.txt
```

### mm39 / GRCm39

```bash
wget https://resources.aertslab.org/cistarget/databases/mus_musculus/mm39/refseq_r108/mc_v10_clust/gene_based/mm39_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

# Annotations and TF list as above (MGI symbols are stable)
wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl
wget https://resources.aertslab.org/cistarget/tf_lists/allTFs_mm.txt
```

---

## Drosophila melanogaster (dm6)

```bash
wget https://resources.aertslab.org/cistarget/databases/drosophila_melanogaster/dm6/flybase_r6.02/mc_v10_clust/gene_based/dm6_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.flybase-m0.001-o0.0.tbl
```

---

## Database Choice: 10 kb vs 500 bp

| Database window | Use when | Trade-offs |
|---|---|---|
| **10 kb up + 10 kb down** | Default; complex regulation, distal enhancers expected | Bigger file, more noise per regulon |
| 500 bp up + 100 bp down | Promoter-centric biology (housekeeping genes, simple eukaryotes) | Faster, more specific, may miss distal enhancers |

Start with 10 kb unless you have a clear reason to limit yourself to promoters.

---

## One-Shot Download Scripts

### Human (hg38) complete setup

```bash
#!/bin/bash
set -euo pipefail
mkdir -p pyscenic_databases && cd pyscenic_databases

echo "Downloading hg38 cisTarget database..."
wget -q --show-progress \
  https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

wget -q --show-progress \
  https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl

wget -q --show-progress \
  https://resources.aertslab.org/cistarget/tf_lists/allTFs_hg38.txt

echo "Done."
ls -lh
```

### Mouse (mm10) complete setup

```bash
#!/bin/bash
set -euo pipefail
mkdir -p pyscenic_databases && cd pyscenic_databases

wget -q --show-progress \
  https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

wget -q --show-progress \
  https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl

wget -q --show-progress \
  https://resources.aertslab.org/cistarget/tf_lists/allTFs_mm.txt

ls -lh
```

---

## Disk and Memory

| Species | Total | Ranking DB | TF list |
|---|---|---|---|
| Human (hg38) | ~1.2 GB | 1.1 GB | 40 KB |
| Mouse (mm10) | ~950 MB | 900 MB | 35 KB |
| Mouse (mm39) | ~1.0 GB | 950 MB | 35 KB |
| Fly (dm6) | ~400 MB | 380 MB | 20 KB |

Put the databases on SSD if you can — cisTarget does a lot of random-access
reads. NFS-mounted databases work but are noticeably slower.

---

## Verifying a Download

```bash
ls -lh *.feather *.tbl
```

Spot-check from Python:

```python
import pandas as pd
df = pd.read_feather("hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather")
print(df.shape)        # expect roughly (20000, 20000) for hg38
print(df.iloc[:3, :5])
```

If the file is much smaller than the table above suggests, it is truncated —
re-download.

---

## When Aerts-lab Mirrors Are Down

If `resources.aertslab.org` is unreachable, the same databases are mirrored
on Zenodo (search "Aerts lab cisTarget"). Track the v10nr clustered release
to stay compatible with current pySCENIC.

---

## References

- cisTarget portal: https://resources.aertslab.org/cistarget/
- Van de Sande B, et al. (2020) A scalable SCENIC workflow for single-cell
  gene regulatory network analysis. *Nature Protocols* 15:2247–2276.
- Aibar S, et al. (2017) SCENIC: single-cell regulatory network inference and
  clustering. *Nature Methods* 14(11):1083–1086.
