# S-PrediXcan and S-MultiXcan best practices

S-PrediXcan applies pre-fitted gene expression prediction models (typically GTEx v8 MASHR) to GWAS summary statistics, yielding gene-level association statistics in minutes per tissue. S-MultiXcan aggregates the per-tissue results into a single cross-tissue p-value per gene.

## When S-PrediXcan is the right tool

✅ You want fast, scalable TWAS across many tissues.
✅ A single MASHR prediction per gene is acceptable (no need for FUSION's multi-model robustness check).
✅ You will pair it with an **external** COLOC step (this skill's `colocalization_analysis.py`).

❌ You need conditional / joint analysis at multi-gene loci → use FUSION.
❌ You need multi-model R² comparison → use FUSION.
❌ Your GWAS is GRCh37 and you cannot lift over → MASHR weights are GRCh38; either lift or fall back to the legacy `gtex_v7` weights (lower power).

## Inputs in the canonical schema

The CLI invocation built by `run_spredixxcan.py`:

```
python -m metaxcan.SPrediXcan \
  --model_db_path gtex_v8_mashr_<TISSUE>.db \
  --covariance    gtex_v8_<TISSUE>_covariance.txt.gz \
  --gwas_file     gwas_harmonized.txt \
  --snp_column SNP \
  --effect_allele_column A1 \
  --non_effect_allele_column A2 \
  --beta_column BETA \
  --pvalue_column P \
  --output_file results/<TISSUE>.csv
```

Column overrides are exposed at the wrapper level (`--snp-col`, `--ea-col`, `--oa-col`, `--beta-col`, `--p-col`) if your GWAS uses different names.

## Outputs

| Column | Meaning |
|---|---|
| `gene` | ENSG ID |
| `gene_name` | Gene symbol |
| `zscore` | TWAS Z-score |
| `effect_size` | Predicted effect of a 1-SD expression increase |
| `pvalue` | Two-sided p-value |
| `var_g` | Variance of predicted expression |
| `pred_perf_r2` | Cross-validation R² of the prediction model |
| `pred_perf_pval` | Cross-validation p-value |
| `n_snps_used` | SNPs in common between GWAS and weights |
| `n_snps_in_cov` | Total weights in the prediction model |

Filter to `n_snps_used / n_snps_in_cov > 0.5` to drop genes where the GWAS misses too many weights.

## Multiple-testing correction

For a single tissue, Bonferroni at p < 0.05 / (number of genes tested) is the standard. For 5 tissues × ~5,000 genes each, the conservative threshold is 0.05 / 25,000 = 2 × 10⁻⁶. If you also run S-MultiXcan, account for the additional ~22,000 cross-tissue tests separately — do not pile them onto the per-tissue Bonferroni.

## Sign convention

The MASHR weights are oriented to the effect allele (A1). The TWAS Z-score's sign is therefore:

```
Z > 0  ⇔  higher predicted expression associates with higher GWAS trait
Z < 0  ⇔  higher predicted expression associates with lower GWAS trait
```

`interpret_therapeutic_direction.py` consumes this convention directly. If your weight file uses a different sign convention, document the flip and adjust the post-processing.

## S-MultiXcan: when to run

Run S-MultiXcan **in addition** to S-PrediXcan, not instead of it. The cross-tissue meta-analysis:

- adds power for genes whose effect is consistent across tissues but modest per-tissue
- spreads multiple-testing across one test per gene instead of one per gene-tissue pair
- gives a single, summary statistic to compare across studies

The downside is loss of tissue-specific direction; for therapeutic interpretation you still need a focused per-tissue TWAS.

S-MultiXcan needs the SNP-SNP covariance file (`gtex_v8_expression_covariance.txt.gz`, available from PredictDB) and a directory of all 54 tissue weight DBs.

## Sanity checks

After every per-tissue run:

1. **Number of genes tested.** Expect 5,000–15,000 per tissue. < 3,000 implies a missing-data problem (wrong weight set or unharmonised GWAS).
2. **Median n_snps_used / n_snps_in_cov.** Expect > 0.5. < 0.3 implies a build mismatch.
3. **Number of genome-wide-significant genes.** Expect 5–200 for a moderate-sized GWAS. Zero is a red flag for QC or tissue mismatch; > 500 invites a pleiotropy concern.
4. **QQ plot.** Should hug the diagonal until the right-tail lift; an "inflated" QQ at the head suggests confounding leakage that wasn't removed at LDSC time.

## Common errors

**`Could not align GWAS to model`.** Almost always a column-name mismatch. Re-run `validate_gwas_sumstats.py` and confirm `A1` is the effect allele.

**Empty results CSV.** Build mismatch between GWAS (GRCh37) and MASHR weights (GRCh38). Lift over (`UCSC liftOver` or `CrossMap`) before retrying.

**`Cannot find model_db`**. The `--model_db_path` argument must point to the `.db` file, not a directory. Double-check paths.

**Memory blow-up on S-MultiXcan**. 54 tissues × 22,000 genes × covariance is ~16 GB peak. Run on a server, not a laptop.

**`pvalue` extremely close to 0**. Floating-point underflow at very strong signals. Either report `p < 1e-300` or recompute on the log scale.

## Cross-tissue colocalisation

S-MultiXcan does **not** distinguish causal from LD-mediated effects across tissues. Always re-run COLOC at the lead tissue (highest per-tissue Z) before claiming a target. The pipeline does this automatically when you forward S-MultiXcan-significant genes to `colocalization_analysis.py`.

## References

- Barbeira AN, et al. (2018). Exploring the phenotypic consequences of tissue-specific gene expression variation inferred from GWAS summary statistics — S-PrediXcan. *Nat Commun* 9:1825.
- Barbeira AN, et al. (2019). Integrating predicted transcriptome from multiple tissues improves association detection — S-MultiXcan. *PLoS Genet* 15:e1007889.
- MetaXcan repo: <https://github.com/hakyimlab/MetaXcan>
- PredictDB (MASHR weights): <https://predictdb.org/>
