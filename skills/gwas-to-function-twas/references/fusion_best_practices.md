# FUSION best practices

FUSION is the reference TWAS implementation. It combines per-gene expression-prediction models with GWAS summary statistics to produce a Z-score per gene; it also produces several auxiliary statistics (coloc PP4, joint analysis, conditional analysis) that S-PrediXcan does not.

## When to choose FUSION over S-PrediXcan

| Question | FUSION | S-PrediXcan |
|---|---|---|
| Multi-model robustness | ✔ (top1, enet, lasso, bslmm) | ✘ (single MASHR model) |
| Built-in colocalisation | ✔ | ✘ (use COLOC separately) |
| Fast tissue scan | ✘ (hours per tissue) | ✔ (minutes per tissue) |
| Large-trait discovery | ✘ (memory ceilings on chr6/HLA) | ✔ |
| Conditional + joint analysis | ✔ | partial via S-MultiXcan |

**Rule of thumb:** S-PrediXcan + external COLOC for the recommended Tier 2 pipeline; switch to FUSION when you need multi-model robustness, the per-model R² breakdown, or conditional analyses around a known locus.

## Prediction-model menu

FUSION fits four prediction models on the GTEx reference and exposes them via `--models`:

- **top1** — single best-eQTL SNP per gene. Robust, very fast, weak when multiple eQTLs contribute.
- **enet** — elastic net. Usually the best single estimator for most genes.
- **lasso** — L1 only. Slightly more interpretable, more sparse.
- **bslmm** — Bayesian sparse linear mixed model. Strongest when the true architecture is sparse-plus-polygenic.

Default to all four; FUSION reports the best model per gene by cross-validation R². Genes where no model achieves p < 0.05 in cross-validation are excluded from association testing (the `MODELS_TESTED` and `MODELS_BEST` columns of the output explain why).

## Required inputs

1. **Sumstats file** in LDSC munged form (`SNP, A1, A2, Z, P, N`). Use LDSC's `munge_sumstats.py` or the `validate_gwas_sumstats.py` script and add a `Z = BETA / SE` column.
2. **`<tissue>.pos`** index file giving gene IDs and chromosome locations.
3. **Per-chromosome RData files** with the trained weights — distributed by tissue at <http://gusevlab.org/projects/fusion/>.
4. **LD reference panel** (`1000G.EUR.<chr>.bed/.bim/.fam`) for the joint and conditional analyses.

## CLI parameters worth tuning

```
--sumstats <file>                  # munged GWAS
--weights  <tissue>.pos            # FUSION manifest for the tissue
--weights_dir <dir>                # parent dir of the per-chromosome RData
--ref_ld_chr <prefix>              # 1000G LD reference root, e.g. "LDREF/1000G.EUR."
--chr <i>                          # one chromosome at a time
--out <prefix>                     # output prefix
--coloc_P                          # default 0.05 — FUSION runs coloc when GWAS p < this
--models                           # repeat: --models enet --models lasso --models bslmm
--max_impute                       # default 0.5 — skip a gene if >50% of weights missing
--allow_strand_ambig FALSE         # safer for typical GWAS
```

`run_fusion.py` in this skill exposes these via `--models` and `--ref-ld-panel`. Tweak chunk-by-chunk inside the script if you need a non-default `--coloc_P` or `--max_impute`.

## Output columns

Each gene-tissue test produces a row with at minimum:

| Column | Meaning |
|---|---|
| `ID` | Gene ID (ENSG…) |
| `CHR`, `P0`, `P1` | Gene boundaries |
| `MODEL` | Best model selected (top1/enet/lasso/bslmm) |
| `MODELCV.R2` | Cross-validation R² |
| `TWAS.Z`, `TWAS.P` | Test statistic and p-value |
| `COLOC.PP0..PP4` | COLOC posteriors when GWAS p < `--coloc_P` |
| `JOINT.MODEL`, `JOINT.Z`, `JOINT.P` | Conditional + joint analysis when multiple genes co-locate |

The pipeline downstream of `run_fusion.py` expects at least `GENE` (canonical mapping from `ID`), `CHR`, `TWAS.Z`, `TWAS.P`, optionally `COLOC.PP4`. If you alias FUSION's column names, do it in a thin post-processing step.

## Memory and time budgeting

- Per chromosome × tissue: 2–6 GB peak memory, 30–60 minutes wall clock.
- Chromosome 6 (HLA) routinely spikes to 16–32 GB — run it last or skip with `--exclude_mhc`.
- 22 chromosomes × 5 tissues ≈ 5–12 hours on a single 32 GB box.

## Common pitfalls

**Missing weights for genes.** FUSION skips genes whose prediction model didn't pass cross-validation in the original training. Expect 5,000–15,000 testable genes per tissue, not the full ~20,000 GTEx set.

**Strand ambiguity at A/T, C/G SNPs.** Default `--allow_strand_ambig FALSE` is safer. If you have eaf, you can re-enable for marginal power; otherwise leave it off.

**Joint vs marginal Z-score divergence.** When several genes in a region all have strong marginal TWAS hits, the joint analysis reports which is actually independent. Use the joint result for fine-mapping; report both.

**FUSION-coloc PP4 lower than expected.** FUSION's internal COLOC is approximate — it uses the FUSION LD reference and a simpler prior. For publication, re-run a dedicated COLOC (this skill's `colocalization_analysis.py`) with the tissue-matched eQTL summary stats.

**Imputation rate dropping a gene.** If `--max_impute 0.5` rejects too many genes, lift the GWAS to the same build as the weights instead of relaxing the threshold.

## Recommended FUSION workflow

```
for tissue in $(cat selected_tissues.txt); do
  for chr in $(seq 1 22); do
    Rscript FUSION.assoc_test.R \
      --sumstats gwas.munged.gz \
      --weights weights/${tissue}.pos \
      --weights_dir weights/ \
      --ref_ld_chr LDREF/1000G.EUR. \
      --chr ${chr} \
      --coloc_P 5e-5 \
      --out results/fusion/${tissue}_chr${chr}
  done
done
```

`run_fusion.py` wraps this loop, with per-tissue concatenation and `--correction bonferroni|fdr` for multiple-testing control.

## References

- Gusev A, et al. (2016). Integrative approaches for large-scale TWAS — FUSION. *Nat Genet* 48:245–252.
- Gusev A, et al. (2018). Transcriptome-wide association study of schizophrenia and chromatin activity yields mechanistic disease insights. *Nat Genet* 50:538–548.
- FUSION repository and docs: <http://gusevlab.org/projects/fusion/>
