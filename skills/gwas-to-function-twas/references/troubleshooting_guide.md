# Troubleshooting guide

Beyond the per-issue table in the SKILL.md, the failures below recur often enough to deserve standalone diagnosis steps.

## Pipeline-wide

### "I got zero significant TWAS genes."

Order of investigation:

1. **Run validate first**, confirm λGC and median N. If λGC < 1.05 and median N < 5,000, the GWAS lacks power for TWAS regardless of method.
2. **Confirm the right tissues.** Read `tissue_reference_guide.md` and double-check.
3. **Re-run with a relaxed multiple-testing correction** (FDR < 0.05 instead of Bonferroni). If you get hits at FDR but none at Bonferroni, report them with the correction declared.
4. **Try S-MultiXcan** for cross-tissue power gain.
5. **Try FUSION** as an orthogonal pipeline; its multi-model approach can recover signals that S-PrediXcan misses.
6. **Check whether the GWAS has *any* genome-wide-significant SNPs.** If the GWAS itself has only sub-threshold hits, TWAS will not rescue it.

### "Too many significant TWAS genes."

A pleiotropic GWAS will produce hundreds of nominally TWAS-significant hits, most of which are LD artefacts. Always:

1. Apply Bonferroni at the per-tissue level.
2. Filter at COLOC PP.H4 > 0.8 — this typically eliminates ~50% of TWAS hits.
3. Cross-check with multi-layer consistency. Single-layer-only hits at otherwise quiet loci are usually LD-mediated.
4. Inspect the lead variants in `genetic-variant-annotation` — many TWAS "hits" turn out to be HLA, MAPT inversion region, APOE, ABO, FTO, or other pleiotropic loci.

### "FUSION ran for hours and produced no output."

- Confirm `Rscript` is on PATH; `which Rscript`.
- Confirm `FUSION.assoc_test.R` runs in a one-off test invocation with `--help`.
- Reduce the chromosome range with `--chr 22` for a smoke test.
- Inspect FUSION's `.log` output in the per-chr output directory; FUSION writes verbose diagnostics there.

### "S-PrediXcan crashed with `KeyError: 'A1'`."

The MetaXcan CLI expects exactly the column names you pass. Re-run with `--effect_allele_column EA` or whatever your column is. The `run_spredixxcan.py` wrapper exposes `--ea-col`, `--oa-col`, `--snp-col` for this.

### "COLOC PP4 looks much lower than expected for known loci."

Two common causes:

1. **eQTL summary statistics restricted to a narrow window** — COLOC needs SNPs across the full ±500 kb region. If the eQTL data is gene-body-only, you will get PP3 ("different causal variants") inflated.
2. **GWAS and eQTL using different LD references.** Convert both to the same panel (1000 Genomes EUR is the safe default) and rerun.

### "Cis-MR for a gene fails with `<3 valid instruments`."

The script needs at least 3 LD-pruned instruments at p < 5e-8 in the eQTL data, with a fallback to p < 5e-6. If neither tier yields 3 instruments, that gene cannot be tested by cis-MR; report a Tier-2 (TWAS + COLOC) call instead.

### "Multi-layer analysis returns mostly `low` confidence."

That is the system working as designed — most genes have at least one disagreement when you stack four orthogonal evidence streams. Focus on the `high`-confidence subset (typically 5–20 genes per trait) for advancement. If `high`-confidence is empty, your GWAS / tissue choice is probably not informative for the trait.

## Input-data problems

### "Allele mismatch / strand flip errors at QC time."

`validate_gwas_sumstats.py` removes ambiguous A/T and C/G SNPs with `--remove-ambiguous`. If the underlying GWAS reports allele frequency (`EAF`), you can resolve palindromes by direction; otherwise drop them.

### "Median N is much lower than published GWAS N."

The published "N" is often the maximum across SNPs; the median across SNPs can be 30–70% lower because of variable imputation quality. Use the median as a lower bound on per-SNP power.

### "GWAS has OR but no BETA."

`validate_gwas_sumstats.py` converts OR to BETA automatically (BETA = log(OR)). If the OR column is named non-canonically, rename first.

### "eQTL files don't follow the `<tissue>/<gene>.eqtl.txt` convention."

Adapt `colocalization_analysis.py` and `mendelian_randomization.py`. The functions are short; replace the `eqtl_file = eqtl_dir / tissue / f"{gene}.eqtl.txt"` line with whatever convention you have. Keep the columns canonical (`SNP, CHR, BP, A1, A2, BETA, SE, P, N`).

## Compute / environment

### "OOM on chromosome 6."

FUSION on chr 6 (HLA) is the worst case. Workarounds:

- Use S-PrediXcan instead.
- FUSION's `--exclude_mhc` skips chr 6 of the LD reference panel.
- Run chr 6 alone on a large-memory node (64+ GB).

### "Python `metaxcan` import works but `python -m metaxcan.SPrediXcan` fails."

The PyPI distribution sometimes ships without the entry points. Reinstall from GitHub:

```bash
pip uninstall metaxcan
pip install git+https://github.com/hakyimlab/MetaXcan.git
```

### "Rscript not found on macOS."

R installs to `/opt/homebrew/bin/Rscript` on Apple Silicon and `/Library/Frameworks/R.framework/Resources/bin/Rscript` for the official installer. Add the right directory to PATH or pass the absolute path to the script.

### "All scripts run but the Excel report has no Ranked_Targets sheet."

`Ranked_Targets` only appears when `--multilayer` is provided. Without multi-layer consistency, the ranking cannot be computed and the sheet is omitted.

## Sanity-check recipe

Before believing any final result:

1. Manhattan plot has the expected lead SNPs in the right loci.
2. QQ plot shows mild λ inflation but no head-of-curve deviation.
3. Bonferroni-significant genes overlap a literature-validated control set (e.g. LDLR + PCSK9 + LIPA for LDL-CAD).
4. The top three ranked targets have published functional follow-up or already-marketed drugs (CAD: HMGCR, PCSK9, IL6R; T2D: GIPR, GLP1R, GCK).

If those check pass, the pipeline is doing its job; if any fail, work backwards through the per-phase logs.
