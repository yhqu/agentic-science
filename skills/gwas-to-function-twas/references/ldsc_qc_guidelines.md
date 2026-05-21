# LDSC QC guidelines

Linkage Disequilibrium Score Regression (LDSC) is the standard tool for distinguishing **polygenicity** (real, distributed signal) from **confounding** (population stratification, cryptic relatedness, technical artefacts) in GWAS summary statistics. Run it before TWAS — it costs minutes and tells you whether the inflation you see is the genome talking or the assay misbehaving.

## What LDSC produces

For a univariate run (`ldsc.py --h2 sumstats.gz --ref-ld-chr ... --w-ld-chr ...`):

| Metric | Meaning |
|---|---|
| **h2 (Liability)** | SNP-heritability on the liability scale (binary traits). |
| **Intercept** | What the genomic-control λ would equal in the absence of polygenicity. Expected = 1 under no confounding. |
| **Ratio** | (Intercept − 1) / (Mean χ² − 1). What fraction of inflation is confounding vs polygenic. |
| **SE** for each | Block-jackknife. |

## Interpretation thresholds

| Intercept | Ratio | Verdict |
|---|---|---|
| ≤ 1.02 | < 0.10 | Excellent — inflation is essentially all polygenic. |
| ≤ 1.05 | < 0.15 | Acceptable — modest confounding, proceed but document. |
| 1.05–1.10 | < 0.20 | Borderline — consider sensitivity analyses, flag clearly. |
| > 1.10 | > 0.20 | Problematic — re-QC: check PC adjustment, sample overlap, related individuals. |

A high mean χ² with intercept ≈ 1 is **good news**: the GWAS is well-powered (the χ² is inflated because there is real heritable signal, not because of confounding).

## Mean χ² as a power signal

```
mean_chi2 = mean(z^2) ≈ 1 + intercept + N * h2_per_M
```

For TWAS to find anything, mean χ² should be > 1.10 — below that, even the best TWAS will not detect non-coding effector genes.

## Common failure modes

**Intercept > 1.10 with ratio > 0.20.** The signal is being driven by stratification or technical artefacts. Likely fixes:

- Add more principal components to the GWAS regression (10–20 is common).
- Drop related individuals (kinship > 0.0884).
- Exclude population outliers (PC-1 outliers > 6 σ).
- Re-run after pruning the GWAS to common variants (MAF > 0.01).

**Intercept ≈ 1 but mean χ² near 1.** The GWAS is under-powered. Possible fixes:

- Increase N (combine with sibling/parental data, use proxy phenotypes).
- Consider that the trait is genuinely low-heritability — TWAS will not rescue this.

**Intercept < 1.** Suggests over-correction (too many PCs) or a bug in the inflation step of the GWAS pipeline.

## Partitioned heritability for tissue selection

Run `ldsc.py --h2 sumstats.gz --ref-ld-chr cell_type/<tissue>` over GTEx-derived annotations to identify tissues whose epigenetic / expression annotations are enriched for heritability. The output (`<tissue>.cell_type_results.txt`) ranks tissues by enrichment p-value; feed it to `select_reference_panel.py --ldsc-results`.

The required annotation files come bundled with LDSC's `cell_type_groups.tgz` distribution; for GTEx-specific annotations, use the LDSC-prepared GTEx files at <https://alkesgroup.broadinstitute.org/LDSC/>.

## QC report template

When writing up, always state:

```
LDSC: h2 (liability) = 0.121 (SE 0.008), intercept = 1.014 (SE 0.007),
ratio = 0.06 (SE 0.03), mean chi^2 = 1.21.
Conclusion: inflation is overwhelmingly polygenic; TWAS proceeded
without re-QC.
```

If the ratio is borderline, name the sensitivity analyses you ran (drop chr 6, drop HLA region, re-run with 20 PCs etc.).

## Munge step gotchas

`munge_sumstats.py` is the LDSC preparation step; it expects `SNP, A1, A2, P` and at minimum one of `N` or `BETA, SE`. Frequent issues:

- **Non-standard column names** — pass `--snp`, `--a1`, etc. or rename before piping in.
- **OR instead of BETA** — `--signed-sumstats OR,1` tells munge that OR > 1 means risk-increasing.
- **No N per SNP** — supply a single `--N` value (median across the GWAS).
- **No effect direction** — LDSC's univariate h2 does not require signs, but anything involving genetic correlation will fail.

## Cross-ancestry caveat

LDSC requires the LD reference to match the GWAS ancestry. The default 1000 Genomes EUR LD scores fit European-ancestry GWAS only. For East Asian GWAS, use the EAS LD scores; for trans-ancestry meta-analyses, run LDSC separately per ancestry and meta-analyse heritability with a fixed-effects scheme.

## References

- Bulik-Sullivan B, et al. (2015). LD Score regression distinguishes confounding from polygenicity in GWAS. *Nat Genet* 47:291–295.
- Finucane HK, et al. (2015). Partitioning heritability by functional annotation using GWAS summary statistics. *Nat Genet* 47:1228–1235.
- Finucane HK, et al. (2018). Heritability enrichment of specifically expressed genes identifies disease-relevant tissues and cell types. *Nat Genet* 50:621–629.
