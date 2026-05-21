---
id: "skill_60e32acd43894aa19a9725efbce1e777"
name: "polygenic-risk-score-prs-catalog"
display-name: "Polygenic Risk Scores from the PGS Catalog"
short-description: "Apply published, peer-reviewed polygenic score weights from the PGS Catalog to target genotypes, with multi-trait scoring and ancestry-stratified reporting. Use when you need PRS without re-fitting weights from raw GWAS summary statistics."
category: "genetics"
keywords: "polygenic risk score, PRS, PGS Catalog, bigsnpr, 1000 Genomes, multi-trait scoring, ancestry, cardiometabolic, genome scoring"
version: "1.0"
last-updated: "2026-05-20"
---

# Polygenic Risk Scores from the PGS Catalog

The [PGS Catalog](https://www.pgscatalog.org/) curates over 5,000 peer-reviewed polygenic score weights produced by published GWAS pipelines. This skill applies those weights to a target genotype set using `bigsnpr::big_prodVec`, harmonising allele coding on the fly. It scores one or many traits in a single run, ranks individuals by z-score and percentile, and produces ancestry-stratified comparisons against the 1000 Genomes Phase 3 panel.

The bundled demo scores a five-trait cardiometabolic panel (coronary artery disease, type 2 diabetes, LDL cholesterol, BMI, systolic blood pressure) for all 2,490 individuals in 1000 Genomes Phase 3.

## When to Use This Skill

✅ **Use when:**
- You want a PRS for a trait that already has a published PGS Catalog score (5,000+ traits to choose from)
- You need **multi-trait scoring** (cardiometabolic risk panel, neurodegenerative panel, etc.) with shared population labels
- You need to compare individual scores against an **ancestry-matched reference distribution**
- The target genotypes are in PLINK binary format (.bed/.bim/.fam)
- You want a result in minutes, not hours — no LD computation, no GWAS QC

❌ **Do not use when:**
- You want to **build** a PRS from raw GWAS summary statistics (use LDpred2, PRS-CS, or sbayesR — see [gwas-to-function-twas](../gwas-to-function-twas/) and related skills)
- No published PGS Catalog score exists for your trait — search first with `search_pgs_catalog("…")`
- The target genotypes are in non-PLINK formats (BGEN, VCF) — convert first with PLINK 2.0 or `bcftools`
- You need **per-variant heritability decomposition** or **causal-effect estimation** — use Mendelian randomization (see [mendelian-randomization-twosamplemr](../mendelian-randomization-twosamplemr/))
- You need PRS for a sample of < ~100 individuals and lack a comparator — the z-scores will be unstable

## Quick Start

End-to-end demo (downloads 1000 Genomes + scores 5 traits + plots + exports):

```r
setwd("skills/polygenic-risk-score-prs-catalog")
source("scripts/load_reference_data.R")
ref_data <- load_reference_data()                # ~5–10 min first time

source("scripts/load_pgs_weights.R")
trait_weights <- load_demo_weights()             # ~2–5 min

source("scripts/score_traits.R")                 # ~30 s for 5 traits

source("scripts/generate_plots.R")
generate_all_plots(all_results, output_dir = "results")

source("scripts/export_results.R")
export_all(all_results, output_dir = "results")
```

After completion you should have ~13 plots (5 distributions, 5 by-population boxplots, 3 dashboard plots) and 7 result files in `results/`.

## Installation

| Package | Version | License | Commercial use | Install |
|---|---|---|---|---|
| R | ≥ 4.0 | GPL-2 | Permitted | CRAN |
| bigsnpr | ≥ 1.12 | GPL-3 | Permitted | `remotes::install_github("privefl/bigsnpr")` |
| bigstatsr | ≥ 1.5 | GPL-3 | Permitted | bundled with bigsnpr |
| data.table | ≥ 1.14 | MPL-2.0 | Permitted | `install.packages("data.table")` |
| ggplot2 | ≥ 3.4 | MIT | Permitted | `install.packages("ggplot2")` |
| ggprism | ≥ 1.0.3 | GPL-3 | Permitted | `install.packages("ggprism")` |
| dplyr | ≥ 1.1 | MIT | Permitted | `install.packages("dplyr")` |
| jsonlite | ≥ 1.8 | MIT | Permitted | `install.packages("jsonlite")` |
| R.utils | ≥ 2.12 | LGPL-2.1 | Permitted | `install.packages("R.utils")` |

Bootstrap line:

```r
install.packages(c("remotes","data.table","R.utils","ggplot2","ggprism",
                   "dplyr","jsonlite"))
remotes::install_github("privefl/bigsnpr")
```

Scripts install missing dependencies on first use; no manual setup is required.

## Inputs

**Target genotypes** — PLINK binary trio (.bed/.bim/.fam). Build must match the PGS scoring file (default GRCh37 for the demo because 1000 Genomes Phase 3 is GRCh37). Use PLINK 2.0 to lift over if needed.

**PGS Catalog score IDs** — strings of the form `PGS000018`. Find them with `search_pgs_catalog("trait name")`. The demo uses:

| Short | Trait | PGS Catalog ID |
|---|---|---|
| CAD | Coronary artery disease | PGS000018 |
| T2D | Type 2 diabetes | PGS000014 |
| LDL | LDL cholesterol | PGS000062 |
| BMI | Body mass index | PGS000027 |
| SBP | Systolic blood pressure | PGS000299 |

**Genome build** — `"GRCh37"` (default) or `"GRCh38"`. The PGS Catalog provides "harmonized" scoring files for both builds (`_hmPOS_GRCh37.txt.gz`, `_hmPOS_GRCh38.txt.gz`).

**Optional reference panel** — by default the workflow downloads 1000 Genomes Phase 3 (2,490 individuals, 26 populations grouped into 5 super-populations: AFR, AMR, EAS, EUR, SAS). You can pass your own PLINK genotypes instead of the demo panel to score real samples.

## Outputs

All outputs land in `output_dir/` (default `results/`).

**Per-trait files**

| File | Contents |
|---|---|
| `prs_scores_<trait>.csv` | Per-individual `IID`, raw PRS, z-score, percentile, population labels |
| `distribution_<trait>.png/svg` | Histogram of z-scored PRS |
| `population_<trait>.png/svg` | Boxplot of z-scored PRS by super-population |

**Combined / dashboard files**

| File | Contents |
|---|---|
| `combined_prs_scores.csv` | Wide-format (one row per individual; one column per trait; composite mean z and percentile) |
| `prs_correlation_matrix.csv` | Pearson r between all trait PRSes |
| `population_summary.csv` | Mean ± SD of each trait by super-population, plus composite |
| `match_reports.csv` | Per-trait variant-matching summary (input weights, matched, unmatched) |
| `dashboard_correlation_matrix.png/svg` | Heatmap of the trait-trait PRS correlations |
| `dashboard_composite_risk.png/svg` | Density of composite risk by population |
| `dashboard_population_heatmap.png/svg` | Mean z-score per trait × super-population |
| `prs_analysis.rds` | Complete R object (load with `readRDS()`) — contains all per-trait scores, weights, metadata, and parameters |
| `analysis_report.txt` | Plain-text summary suitable for inclusion in a PI report |

**Downstream consumers** of `prs_analysis.rds`: phenotype-association studies (`lm(phenotype ~ prs)`), risk stratification dashboards, [genetic-target-hypothesis](../genetic-target-hypothesis/).

## Clarification Questions

⚠️ **CRITICAL: ASK THIS FIRST**

**Q1. Do you have genotype data, or do you want the demo on 1000 Genomes Phase 3?**
If you have data: confirm PLINK trio path, sample size, genome build, ancestry. If the demo: confirm it is fine to download ~3 GB of reference genotypes the first time.

Then:

**Q2.** Which traits do you want to score? Provide either named PGS Catalog IDs (`PGS000018`, …) or a short list of trait names — I will search the catalog before downloading. Multi-trait scoring is encouraged because it gives you the correlation structure for free.

**Q3.** What genome build is the target? The PGS Catalog harmonised files exist for GRCh37 and GRCh38; mismatched builds give catastrophically low match rates (<5%).

**Q4.** Ancestry of the target sample, if known? PRS portability is poor across ancestries — a PRS trained on EUR-only GWAS may be biased in non-EUR samples even after standardisation against 1000 Genomes.

**Q5.** Output format preference? CSV (default), RDS for downstream R analysis, or both?

**Q6.** Population-stratified reporting? Default is yes when sample-level ancestry labels are available; the 1000 Genomes panel is automatic.

## Standard Workflow

1. **Reference data.** `load_reference_data()` downloads 1000 Genomes Phase 3 via `bigsnpr::download_1000G()` and the population panel from the EBI FTP. Persists to `data/`. Skip this step if you provide your own genotypes — pass them directly to `score_traits.R` instead.
2. **PGS Catalog weights.** `load_demo_weights()` for the five-trait demo or `download_pgs_weights("PGS00xxxx")` for a single trait. The script fetches metadata from the PGS Catalog REST API and the harmonised scoring file from EBI FTP.
3. **Score.** `source("scripts/score_traits.R")` matches each weight to the reference map by chr:pos, flips betas on strand-mismatched alleles, drops the unmatched rows, computes the per-individual sum with `bigsnpr::big_prodVec`, z-scores, ranks, and merges in population labels. Multi-trait composite is the mean z across traits.
4. **Plot.** `generate_all_plots(all_results)` produces the per-trait and dashboard plots in PNG **and** SVG.
5. **Export.** `export_all(all_results)` writes every CSV, the RDS analysis object, and a plain-text summary report.

The orchestration relies on the conventional in-environment names `ref_data`, `trait_weights`, and `all_results` — keep these names if you re-source scripts piecemeal.

## When Scripts Fail

1. **Fix and retry** — Install the missing R package, set `options(timeout = 900)` for slow downloads, rerun.
2. **Modify the script** — If you want a different match strategy (rsID instead of chr:pos), edit `.match_and_score()` in `scripts/score_traits.R`. Comment the change.
3. **Use as a reference** — Read the function body and call `bigsnpr` primitives directly when you need a custom result.
4. **Write from scratch** — Last resort; document why.

## Decision Points

| Decision | Default | Override when |
|---|---|---|
| Genome build | GRCh37 | Target is GRCh38: pass `genome_build = "GRCh38"` to `download_pgs_weights()` |
| Reference panel | 1000 Genomes Phase 3 | Have your own labelled panel: replace `ref_data$obj_bigsnp` and `ref_data$pop_labels` |
| Matching strategy | chr:pos with allele check | If chr:pos rates are <50%, try rsID-based matching (modify `.match_and_score()`) |
| Composite risk | Mean z across traits | Weighted composite when one trait is the primary endpoint: do this in post-processing of `combined_prs_scores.csv` |
| Plot format | PNG + SVG, 300 dpi | PDF: edit `.save_plot()` |
| Demo cohort size | 2,490 (full 1000 Genomes) | Smaller subset: subset `ref_data$obj_bigsnp$fam` before scoring |

## Common Issues

| Issue | Cause | Solution |
|---|---|---|
| `"bigsnpr not found"` | Missing core dependency | `remotes::install_github("privefl/bigsnpr")` |
| Download timeout | Slow connection or busy EBI FTP | `options(timeout = 1800)` before re-running the step |
| Match rate < 50% | Genome build mismatch | Confirm target build; use `_hmPOS_GRCh38.txt.gz` if target is GRCh38 |
| Match rate < 10% even with correct build | Chromosome naming (`chr1` vs `1`) | Use PLINK `--update-name` to harmonise chromosome IDs before scoring |
| `"PGS ID not found"` | Wrong or deprecated ID | `search_pgs_catalog("trait name")` to find current IDs |
| Population means all near 0 | All target samples come from one population, or labels missing | Verify `pop_labels` are joining correctly; PRS z-score is computed against the full reference, so a homogeneous cohort will have near-zero mean |
| `"could not find prs_analysis.rds"` | Scoring step did not run before export | Rerun in order: load_reference_data → load_pgs_weights → score_traits → export |
| Memory error during scoring | Reference panel + weights too large for available RAM | Score one chromosome at a time by subsetting `matched$map_idx`; need ≥ 8 GB RAM for full demo |
| SVG export fails | `svglite` not installed | The script falls back to base R `svg()` automatically — no action needed unless both fail |
| PGS download returns empty file | EBI FTP transient failure | Re-run; the script re-downloads only if the cached file is missing or < 100 bytes |
| Correlation matrix has `NA` rows | A trait had zero matched variants | Inspect `match_reports.csv`; consider an alternative PGS ID for that trait |
| Composite z-score collapses to 0 for everyone | All traits are perfectly anti-correlated, or all near-zero | Inspect `prs_correlation_matrix.csv`; this is rare and usually a sign of a bad PGS for one trait |

## Best Practices

- **Always report the match rate** alongside any PRS — a 30% match rate produces a noisy PRS even if the rank order looks plausible.
- **Z-score against the reference, not the target.** The default uses target-sample statistics; for ancestry-aware risk stratification, compute z against an ancestry-matched reference subset of 1000 Genomes.
- **Multi-trait PRSes correlate within domains.** CAD and LDL share many instruments; do not interpret high correlation as a data error.
- **PGS portability is poor cross-ancestry.** A score trained in UK Biobank EUR may have effect-size attenuation of 40–80% in AFR. Use `population` labels in the boxplots to make this visible.
- **Never report a percentile without the cohort.** "94th percentile" is meaningless without naming whether the comparator is the target sample, an ancestry-matched panel, or 1000 Genomes as a whole.
- Cache the downloaded scoring files; re-running is free after the first download.
- Cite the PGS publication, not just the catalog ID, when reporting results.

## Suggested Next Steps

- **Phenotype association** — regress the PRS column from `combined_prs_scores.csv` against an outcome (`glm(case ~ prs + age + sex + PCs, family = binomial)`) to estimate per-SD effects.
- **Cis-MR cross-check** — pair with [mendelian-randomization-twosamplemr](../mendelian-randomization-twosamplemr/) on the same trait to triangulate population-level causal estimates.
- **Causal-gene discovery** — bring in [gwas-to-function-twas](../gwas-to-function-twas/) to identify which genes drive the polygenic signal in disease-relevant tissues.
- **Variant-level annotation** — for the top loci contributing to a PRS, annotate with [genetic-variant-annotation](../genetic-variant-annotation/).
- **Target prioritisation** — combine PRS, MR, and TWAS evidence in [genetic-target-hypothesis](../genetic-target-hypothesis/) for a full drug-target rationale.

## Related Skills

- [mendelian-randomization-twosamplemr](../mendelian-randomization-twosamplemr/) — Population-level causal effect estimation using genetic instruments.
- [gwas-to-function-twas](../gwas-to-function-twas/) — Identify which genes mediate a GWAS signal via expression.
- [genetic-variant-annotation](../genetic-variant-annotation/) — Functional annotation of variant lists, including those underlying a PRS.
- [genetic-target-hypothesis](../genetic-target-hypothesis/) — Multi-evidence drug-target prioritisation.

## References

### Files in `references/`

- `pgs-catalog-guide.md` — Browsing, searching, citing, and choosing PGS IDs; harmonised file format reference.
- `interpretation-guide.md` — Reading the output files; pitfalls around match rate, ancestry, and percentile inflation.

### Primary citations

- Lambert SA, et al. (2021). The Polygenic Score Catalog as an open database for reproducibility and systematic evaluation. *Nature Genetics* 53:420–425. [doi:10.1038/s41588-021-00783-5](https://doi.org/10.1038/s41588-021-00783-5)
- 1000 Genomes Project Consortium (2015). A global reference for human genetic variation. *Nature* 526:68–74. [doi:10.1038/nature15393](https://doi.org/10.1038/nature15393)
- Privé F, et al. (2022). Portability of 245 polygenic scores when derived from the UK Biobank and applied to nine ancestry groups from the same cohort. *Am J Hum Genet* 109(1):12–23. [doi:10.1016/j.ajhg.2021.11.008](https://doi.org/10.1016/j.ajhg.2021.11.008)
- Khera AV, et al. (2018). Genome-wide polygenic scores for common diseases identify individuals with risk equivalent to monogenic mutations. *Nature Genetics* 50:1219–1224. [doi:10.1038/s41588-018-0183-z](https://doi.org/10.1038/s41588-018-0183-z)
- Wand H, et al. (2021). Improving reporting standards for polygenic scores in risk prediction studies. *Nature* 591:211–219. [doi:10.1038/s41586-021-03243-6](https://doi.org/10.1038/s41586-021-03243-6)

### Online resources

- PGS Catalog: <https://www.pgscatalog.org/>
- PGS Catalog REST API: <https://www.pgscatalog.org/rest/>
- PGS Catalog FTP (harmonised scoring files): <https://ftp.ebi.ac.uk/pub/databases/spot/pgs/>
- bigsnpr package: <https://github.com/privefl/bigsnpr>
- 1000 Genomes panel file: <https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel>
