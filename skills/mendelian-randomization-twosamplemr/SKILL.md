---
id: "skill_47a04da498f246e7a745c09e95846970"
name: "mendelian-randomization-twosamplemr"
display-name: "Two-Sample Mendelian Randomization"
short-description: "Estimate causal effects of an exposure on an outcome using genetic instruments and GWAS summary statistics. Use when you have GWAS for both traits and need a causal (not observational) effect estimate."
category: "genetics"
keywords: "mendelian randomization, MR, causal inference, two-sample MR, TwoSampleMR, IVW, MR-Egger, weighted median, Steiger, MR-PRESSO, OpenGWAS, instrumental variables"
version: "1.0"
last-updated: "2026-05-20"
---

# Two-Sample Mendelian Randomization

Two-sample Mendelian Randomization (MR) treats genetic variants as instrumental variables (IVs) to estimate the causal effect of an exposure on an outcome from GWAS summary statistics alone. Because alleles are randomly assorted at meiosis, MR approximates a lifelong natural experiment that is robust to most kinds of confounding and reverse causation.

This skill wraps the [`TwoSampleMR`](https://github.com/MRCIEU/TwoSampleMR) R package with a fixed, opinionated workflow: instrument extraction, allele harmonization, four complementary MR estimators (IVW, MR-Egger, weighted median, weighted mode), a full sensitivity suite (Cochran's Q, Egger intercept, Steiger, leave-one-out, MR-PRESSO when warranted), four diagnostic plots, and a PDF report.

## When to Use This Skill

✅ **Use when:**
- You have **GWAS summary statistics** (or OpenGWAS IDs) for both an exposure and an outcome
- You want a **causal** effect estimate, not just an observational association
- You need to support a drug-target hypothesis with population genetic evidence (cis-MR or trans-MR)
- You suspect confounding or reverse causation may be inflating an observational estimate
- The two GWAS were performed in **non-overlapping** populations (true two-sample design) or with minimal overlap

❌ **Do not use when:**
- You have **individual-level genotype data only** — use one-sample MR or PRS instead (see [polygenic-risk-score-prs-catalog](../polygenic-risk-score-prs-catalog/))
- The exposure has **fewer than ~3 genome-wide significant SNPs** — MR-Egger requires ≥3, the full sensitivity suite assumes 10+
- You need **non-linear MR** (dose-response curvature) — requires individual-level data and stratified instruments
- You want **multivariable MR with many exposures** — possible with TwoSampleMR but outside the scope of this skill
- The exposure and outcome GWAS overlap substantially (>10% sample overlap) — bias toward observational estimate
- Your GWAS sample size is small (N < 5,000) or the heritability is so low that no significant instruments exist

## Quick Start

LDL cholesterol → coronary heart disease takes ~3–5 minutes via OpenGWAS (network-dependent):

```r
setwd("skills/mendelian-randomization-twosamplemr")
source("scripts/load_data.R")
dat <- load_example_data()                       # OpenGWAS: ieu-a-300 → ieu-a-7

source("scripts/run_mr_analysis.R")
mr_results <- run_mr(dat)
sensitivity <- run_sensitivity(dat, mr_results)

source("scripts/mr_plots.R")
generate_all_plots(mr_results, dat,
                   sensitivity$singlesnp, sensitivity$leaveoneout,
                   output_dir = "mr_results")

source("scripts/export_results.R")
export_all(mr_results, sensitivity, dat, output_dir = "mr_results")
```

**Expected:** IVW beta ≈ 0.4 log-OR per 1-SD LDL, p < 1e-30, no directional pleiotropy, correct Steiger direction. This is the well-replicated MR signal that motivated PCSK9 inhibitors.

## Installation

| Package | Version | License | Commercial use | Install |
|---|---|---|---|---|
| R | ≥ 4.0 | GPL-2 | Permitted | system / CRAN |
| TwoSampleMR | ≥ 0.5.6 | GPL-3 | Permitted | `remotes::install_github("MRCIEU/TwoSampleMR")` |
| ieugwasr | ≥ 0.2.1 | MIT | Permitted | `install.packages("ieugwasr")` |
| ggplot2 | ≥ 3.4 | MIT | Permitted | `install.packages("ggplot2")` |
| ggprism | ≥ 1.0.3 | GPL-3 | Permitted | `install.packages("ggprism")` |
| dplyr | ≥ 1.1 | MIT | Permitted | `install.packages("dplyr")` |
| rmarkdown | ≥ 2.20 | GPL-3 | Permitted | `install.packages("rmarkdown")` |
| MRPRESSO | latest | GPL-2 | Permitted | `remotes::install_github("rondolab/MR-PRESSO")` (optional but recommended) |
| tinytex | latest | MIT | Permitted | `install.packages("tinytex"); tinytex::install_tinytex()` (for PDF reports) |

Bootstrap line:

```r
install.packages(c("remotes","ggplot2","ggprism","dplyr","rmarkdown","ieugwasr"))
remotes::install_github("MRCIEU/TwoSampleMR")
remotes::install_github("rondolab/MR-PRESSO")    # optional
```

The scripts call `.ensure_packages()` and install missing dependencies on first use.

## Inputs

**Option A — OpenGWAS IDs (recommended for fast prototyping)**

Provide an `exposure_id` and `outcome_id` from <https://gwas.mrcieu.ac.uk/>. The scripts handle instrument extraction (`extract_instruments`), LD clumping, and outcome lookup automatically.

**Option B — User-provided summary statistics (CSV or TSV, gzip OK)**

| Column | Description | Example |
|---|---|---|
| `SNP` | rsID | rs693 |
| `beta` | Per-allele effect on the trait, on the appropriate scale | 0.052 |
| `se` | Standard error of `beta` | 0.011 |
| `pval` | Two-sided p-value | 3.2e-7 |
| `effect_allele` | Allele whose effect is reported | A |
| `other_allele` | Reference allele | G |
| `eaf` | Effect-allele frequency (optional but strongly recommended) | 0.31 |
| `ncase` / `ncontrol` | Required for binary outcomes if you want a liability-scale Steiger R² | 60801 / 123504 |

Both files must use the **same genome build** (the SNPs only need to be the same rsIDs; strand harmonization is handled). Beta on the **log-OR** scale for binary traits, raw scale for continuous traits.

## Outputs

All outputs land in `output_dir` (default `mr_results/`):

| File | Format | Contents |
|---|---|---|
| `mr_results.csv` | CSV | IVW, MR-Egger, weighted median, weighted mode estimates (`b`, `se`, `pval`, `nsnp`) |
| `heterogeneity_results.csv` | CSV | Cochran's Q per method |
| `pleiotropy_results.csv` | CSV | MR-Egger intercept test |
| `directionality_results.csv` | CSV | Steiger direction + R² exposure/outcome |
| `single_snp_results.csv` | CSV | Per-SNP Wald ratio |
| `leaveoneout_results.csv` | CSV | LOO sensitivity |
| `harmonized_data.csv` | CSV | SNP-level harmonized exposure + outcome effects |
| `mr_object.rds` | RDS | Complete analysis object, load with `readRDS()` |
| `mr_scatter_plot.png/svg` | Plot | β_exposure vs β_outcome with method regression lines |
| `mr_forest_plot.png/svg` | Plot | Per-SNP and combined Wald ratios |
| `mr_funnel_plot.png/svg` | Plot | Precision vs effect; asymmetry flags pleiotropy |
| `mr_leaveoneout_plot.png/svg` | Plot | Estimate stability under SNP removal |
| `mr_report.pdf` | PDF | Structured analysis report (intro, methods, results, figures, conclusions) |

**Downstream consumers:** `mr_object.rds` plugs directly into target-prioritization workflows like [genetic-target-hypothesis](../genetic-target-hypothesis/) and [gwas-to-function-twas](../gwas-to-function-twas/).

## Clarification Questions

⚠️ **CRITICAL: ASK THIS FIRST**

**Q1. What is the exposure and what is the outcome, and where do their GWAS live?**
Concretely: do you have (a) OpenGWAS IDs (`ieu-a-…`, `ukb-b-…`, etc.), (b) summary statistics files on disk, or (c) only a trait name? If (c), I will help you search OpenGWAS — do not invent IDs.

Then:

**Q2.** Is the outcome **binary** (case/control) or **quantitative**? If binary, do you have `ncase`/`ncontrol` and population prevalence? Without these the Steiger R² for the outcome is approximate.

**Q3.** Are the two GWAS performed in **non-overlapping** samples? Substantial overlap biases MR toward the observational estimate. UK Biobank-on-UK Biobank is the most common offender.

**Q4.** Ancestry of both GWAS — same or different? Cross-ancestry MR is valid but LD reference must match the exposure GWAS for clumping.

**Q5.** Instrument selection: stick with defaults (p < 5e-8, r² < 0.001 within 10 Mb) or use a relaxed threshold (e.g. p < 5e-6) because of low power? Document any relaxation.

**Q6.** Drug-target MR (cis-MR)? If so, restrict instruments to the cis-region of the protein-coding gene (typically ±100–500 kb of the gene boundary) before clumping.

## Standard Workflow

1. **Load and harmonize.** `load_example_data()` for the demo, `load_from_opengwas("ieu-a-…", "ieu-a-…")` for OpenGWAS, or `load_from_files("exposure.csv", "outcome.csv")` for local files. Returns a `dat` data frame with `mr_keep == TRUE` for retained SNPs only.
2. **Run primary MR.** `run_mr(dat)` applies IVW, MR-Egger, weighted median, and weighted mode. Reports F-statistics and flags weak instruments (F < 10).
3. **Run sensitivity suite.** `run_sensitivity(dat, mr_results)` produces Cochran's Q, Egger intercept, Steiger directionality, leave-one-out, single-SNP Wald ratios, and triggers MR-PRESSO automatically when Q is significant.
4. **Plot.** `generate_all_plots(mr_results, dat, sensitivity$singlesnp, sensitivity$leaveoneout)` writes scatter, forest, funnel, and LOO plots in PNG **and** SVG.
5. **Export.** `export_all(mr_results, sensitivity, dat)` writes seven CSVs, an `.rds` analysis object, and renders a PDF report via R Markdown (HTML fallback if no LaTeX).

The script comments document the API; do not reimplement steps inline.

## When Scripts Fail

Failure escalation hierarchy:

1. **Fix and retry (~90% of cases).** Missing R package, OpenGWAS timeout, network blip — install / wait / re-run.
2. **Modify the script (~5%).** If you need a different default (e.g. lower p-value threshold for a cis-MR), edit the script and document the change in a comment.
3. **Use as a reference (~4%).** Read the function bodies, then call lower-level `TwoSampleMR::mr()` / `TwoSampleMR::mr_heterogeneity()` directly. Cite the source.
4. **Write from scratch (~1%).** Last resort; explain in the report why the standard workflow could not run.

## Decision Points

| Decision | Default | Override when |
|---|---|---|
| Instrument p-value threshold | 5e-8 | Low-power exposure: relax to 5e-6, report this clearly |
| LD clumping r² | 0.001 | Long-range LD region or HLA: tighten to 0.0001 |
| LD clumping window | 10 Mb | Compact gene of interest (cis-MR): use 500 kb |
| Primary estimator | IVW (random effects) | Significant Egger intercept: report MR-Egger or MR-PRESSO-corrected IVW as primary |
| Heterogeneity follow-up | MR-PRESSO if Q p < 0.05 | Always rerun MR-PRESSO with NbDistribution ≥ 10,000 if global p is borderline |
| Steiger R² for binary outcome | `get_r_from_lor()` if case/control + EAF available | Without these, flag the R² as approximate in the report |
| Minimum SNPs to proceed | 3 (MR-Egger requires this) | If only IVW makes sense (≥1 SNP), say so explicitly and treat as exploratory |

## Common Issues

| Issue | Cause | Solution |
|---|---|---|
| "No instruments found" | Exposure too weak at p < 5e-8 | Try p < 5e-7 or 5e-6; document the relaxation |
| LD clumping API times out | OpenGWAS server load | Script falls back to no clumping with a warning; rerun later for a clean version |
| "Only N SNPs retained after harmonization" | Strand ambiguity (palindromic A/T, C/G with intermediate EAF) | Provide `eaf` for both files so palindromes can be resolved; otherwise they are dropped |
| Steiger test errors | Sample sizes missing from outcome metadata | Either add `samplesize.outcome` manually or omit Steiger from interpretation |
| Steiger R² implausibly high for binary outcome | Quantitative-trait approximation applied to log-OR | Provide `ncase.outcome`, `ncontrol.outcome`, `eaf.outcome`; script will call `get_r_from_lor()` |
| MR-PRESSO not run | `MRPRESSO` package missing | `remotes::install_github("rondolab/MR-PRESSO")` and rerun the sensitivity step only |
| PDF report fails | LaTeX (`tinytex`) not installed | `tinytex::install_tinytex()`; otherwise the script falls back to HTML, then base R PDF |
| Mean F-statistic < 10 | Weak instruments | MR biased toward null; widen instrument list or accept the limitation in the report |
| Leave-one-out estimate flips on one SNP | Influential / pleiotropic locus (often APOE for lipids; FTO for adiposity) | Investigate biology; consider sensitivity analysis excluding that SNP |
| Egger intercept significant but methods concordant | Some directional pleiotropy, balanced overall | Report MR-PRESSO-corrected IVW alongside primary IVW |
| Discordant methods (IVW positive, Egger negative) | Substantial pleiotropy or low power for Egger | Do **not** claim causality from IVW alone; report both, discuss explicitly |
| Sample overlap > 10% | Same biobank used for both GWAS | Bias toward observational estimate; flag in report; consider MR-Lap or a true two-sample design |

## Best Practices

- Pre-register the exposure → outcome direction. Steiger reverses the test post hoc only with caution.
- **Report all four methods, including non-significant ones.** Suppressing weighted-mode if it disagrees with IVW is reviewer-bait.
- For binary outcomes, always compute the liability-scale R² for Steiger; the quantitative approximation can flip the direction call.
- For drug-target hypotheses, use **cis-MR** (instruments inside the gene ±500 kb) and report the primary cis result before any trans-MR.
- Report mean F-statistic and the minimum F-statistic alongside the primary estimate.
- Investigate discordant or influential SNPs biologically — `APOE`, `FTO`, `ABO`, `HLA` are common pleiotropic loci.
- Replicate in independent cohorts when possible; report whether the GWAS share samples.
- Follow [STROBE-MR](https://doi.org/10.1001/jama.2023.1788) when writing up.

## Suggested Next Steps

After a successful MR analysis:

- **Drug-target validation** → cis-MR on protein-coding instruments using [genetic-target-hypothesis](../genetic-target-hypothesis/) to bring in expression, druggability, and known indications.
- **Effector-gene discovery** → couple summary statistics with TWAS via [gwas-to-function-twas](../gwas-to-function-twas/) to identify the gene whose regulated expression mediates the signal.
- **Variant-level annotation** → run [genetic-variant-annotation](../genetic-variant-annotation/) on the instruments to confirm protein-coding vs. regulatory roles.
- **Polygenic risk score** → if you want individual-level prediction rather than population-level causal inference, switch to [polygenic-risk-score-prs-catalog](../polygenic-risk-score-prs-catalog/).
- **Replication** → repeat the analysis in an independent GWAS pair (e.g. FinnGen + GLGC instead of UKB + CARDIoGRAM) before claiming causality.

## Related Skills

- [polygenic-risk-score-prs-catalog](../polygenic-risk-score-prs-catalog/) — Individual-level genetic risk prediction.
- [gwas-to-function-twas](../gwas-to-function-twas/) — TWAS + colocalization to identify effector genes.
- [genetic-target-hypothesis](../genetic-target-hypothesis/) — Multi-evidence target prioritization workflow.
- [genetic-variant-annotation](../genetic-variant-annotation/) — Functional annotation of instrument SNPs.

## References

### Files in `references/`

- `interpretation-guide.md` — Decision tree, per-table interpretation, common scenarios.
- `method-reference.md` — Theoretical assumptions of each MR method and sensitivity test.

### Primary citations

- Sanderson E, et al. (2022). Mendelian randomization. *Nat Rev Methods Primers* 2:6. [PMC9325878](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9325878/)
- Hemani G, et al. (2018). The MR-Base platform supports systematic causal inference across the human phenome. *eLife* 7:e34408. [doi:10.7554/eLife.34408](https://doi.org/10.7554/eLife.34408)
- Bowden J, et al. (2015). Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. *Stat Med* 34(15):2313–25. [doi:10.1002/sim.6522](https://doi.org/10.1002/sim.6522)
- Bowden J, et al. (2016). Consistent estimation in MR with some invalid instruments using a weighted median estimator. *Genet Epidemiol* 40(4):304–14. [doi:10.1002/gepi.21965](https://doi.org/10.1002/gepi.21965)
- Hartwig FP, et al. (2017). Robust inference in summary-data MR via the weighted mode. *Int J Epidemiol* 46(6):1985–98. [doi:10.1093/ije/dyx102](https://doi.org/10.1093/ije/dyx102)
- Verbanck M, et al. (2018). Detection of widespread horizontal pleiotropy in causal relationships inferred from MR — MR-PRESSO. *Nat Genet* 50(5):693–8. [doi:10.1038/s41588-018-0099-7](https://doi.org/10.1038/s41588-018-0099-7)
- Skrivankova VW, et al. (2021). Strengthening the Reporting of Observational Studies in Epidemiology Using Mendelian Randomization: the STROBE-MR statement. *JAMA* 326(16):1614–21. [doi:10.1001/jama.2021.18236](https://doi.org/10.1001/jama.2021.18236)

### Online resources

- TwoSampleMR package: <https://github.com/MRCIEU/TwoSampleMR>
- OpenGWAS database: <https://gwas.mrcieu.ac.uk/>
- STROBE-MR: <https://strobe-mr.github.io/>
