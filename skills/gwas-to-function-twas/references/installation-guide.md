# Installation guide

This skill ties together five toolchains: Python (S-PrediXcan / S-MultiXcan), R (FUSION, COLOC), GTEx v8 expression weights, eQTL summary statistics, and an LD reference panel. Set each up once and the per-trait runs become straightforward.

## 1. Python environment

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install --upgrade pip
pip install "pandas>=2.0" "numpy>=1.24" "scipy>=1.10" statsmodels \
    metaxcan matplotlib openpyxl requests
```

The `metaxcan` distribution exposes the `metaxcan.SPrediXcan` and `metaxcan.SMulTiXcan` CLIs that `run_spredixxcan.py` and `run_smultixcan.py` invoke.

Verify:

```bash
python -m metaxcan.SPrediXcan --help
```

## 2. R + FUSION

FUSION is an R script that needs the `gusevlab/fusion_twas` GitHub repository on disk and a handful of CRAN packages.

```bash
sudo apt install r-base   # or: brew install r
git clone https://github.com/gusevlab/fusion_twas.git
cd fusion_twas

R -e "install.packages(c('optparse','RColorBrewer','plink2R'),
        repos='https://cloud.r-project.org')"
```

Make sure `FUSION.assoc_test.R` is on your `PATH` or pass `--fusion-script /path/to/FUSION.assoc_test.R` to `run_fusion.py`.

Also install the COLOC R package (used by `colocalization_analysis.py`):

```r
install.packages("coloc")
install.packages("jsonlite")
```

## 3. GTEx v8 expression weights

S-PrediXcan / S-MultiXcan use **MASHR-derived prediction models** from PredictDB.

```bash
mkdir -p weights/GTEx_v8 && cd weights/GTEx_v8

# MASHR models (one .db + one covariance per tissue)
wget "https://zenodo.org/record/3518299/files/mashr_eqtl.tar"
tar -xf mashr_eqtl.tar
```

Each tissue has two files in the same directory:

```
gtex_v8_mashr_<TISSUE>.db
gtex_v8_<TISSUE>_covariance.txt.gz
```

The `--weights weights/GTEx_v8/` argument to `run_spredixxcan.py` expects this layout.

FUSION uses its own per-tissue weight folders distributed at <http://gusevlab.org/projects/fusion/>; layout differs (`GTEx.<tissue>.pos` + per-chromosome RData files).

## 4. LD reference panel

FUSION's default LD reference is the 1000 Genomes EUR subset. Download and unpack:

```bash
wget "https://data.broadinstitute.org/alkesgroup/FUSION/LDREF.tar.bz2"
tar -xjf LDREF.tar.bz2
```

Point `--ref-ld-panel LDREF/` at the result. The files are named `1000G.EUR.<chr>.{bed,bim,fam}`.

For non-European traits, swap to the appropriate 1000 Genomes superpopulation panel from <https://www.well.ox.ac.uk/~wrayner/tools/> or pre-process your own via PLINK.

## 5. eQTL summary statistics

For `colocalization_analysis.py` and `mendelian_randomization.py`, you need per-gene cis-eQTL summary statistics organised as:

```
eqtl_data/GTEx_v8/<tissue>/<gene>.eqtl.txt
```

Columns expected: `SNP, CHR, BP, A1, A2, BETA, SE, P, N` (the same canonical schema as the GWAS). Several sources:

- **GTEx v8 "all associations"** (per-tissue per-gene parquet files at <https://gtexportal.org/>) — convert to per-gene TSVs.
- **eQTL Catalogue** (<https://www.ebi.ac.uk/eqtl/>) — Tabix-indexed; pull per-gene slices with `tabix`.
- **Custom**: any source with the canonical columns will work; rename via pandas in a one-off script.

For a fast sanity check, the bundled MetaXcan distribution includes a tutorial dataset with a small number of genes.

## 6. LDSC (optional but recommended)

LDSC powers the heritability-driven tissue selection alongside the partitioned-LDSC pipeline:

```bash
git clone https://github.com/bulik/ldsc.git
cd ldsc
conda env create --file environment.yml
conda activate ldsc
```

After running LDSC partitioned heritability, the resulting tissue-enrichment table feeds `select_reference_panel.py --ldsc-results`.

## 7. TWAS Hub validation (optional)

`validate_with_twas_hub.py` fetches pre-computed TWAS for many traits from <https://twas-hub.org/>. No installation required, but find the canonical "trait slug" on the hub before running.

## 8. Sanity check

Run the bundled QC step on a small subset of a known GWAS to confirm the toolchain works end-to-end:

```bash
python scripts/validate_gwas_sumstats.py \
    --gwas test_data/cad_sample.txt.gz --build GRCh37 \
    --output /tmp/cad_harmonized.txt
python scripts/run_spredixxcan.py \
    --gwas /tmp/cad_harmonized.txt \
    --weights weights/GTEx_v8/ \
    --tissues <(echo Whole_Blood) \
    --output-dir /tmp/spredixxcan_smoke/
```

If the second command finishes with a non-empty CSV, the install is wired correctly.

## 9. Common install gotchas

- **`metaxcan` vs `MetaXcan`**: the PyPI package is lower-case `metaxcan`. The source repository is `hakyimlab/MetaXcan`. They install the same code.
- **Build mismatch**: GTEx v8 MASHR weights are GRCh38. If your GWAS is GRCh37, lift it over before running S-PrediXcan, or download the legacy GRCh37 weight set (lower power but available).
- **R version**: COLOC ≥ 5.x requires R ≥ 4.0. Some clusters ship R 3.6, which silently breaks the coloc.abf call.
- **`Rscript` not on PATH**: macOS Homebrew installs R into `/opt/homebrew/bin`; add it to your shell rc.
- **PLINK 2.0** for LD clumping if you want to swap the approximate clumping in `mendelian_randomization.py` for proper r²-based pruning.

## 10. Resource expectations

| Phase | Disk | Memory | Wall time per tissue |
|---|---|---|---|
| GWAS QC | < 1 GB | 4 GB | 30 s |
| S-PrediXcan | 20 GB (weights) | 4–8 GB | 5–10 min |
| S-MultiXcan | 50 GB (all tissues) | 16 GB | 20 min |
| FUSION (per chr) | 20–60 GB | 8–32 GB | 1–4 h |
| COLOC | < 1 GB | 4 GB | 5 min for 50 genes |
| cis-MR | < 1 GB | 4 GB | 5 min for 50 genes |
| Druggability | < 100 MB | 1 GB | 30 s |
| Excel export | < 100 MB | 1 GB | 10 s |

A standard cardiovascular run (5 tissues, ~200 significant TWAS genes, full Tier 4) takes about half a day on a 32-core, 64 GB workstation with GTEx weights pre-downloaded.
