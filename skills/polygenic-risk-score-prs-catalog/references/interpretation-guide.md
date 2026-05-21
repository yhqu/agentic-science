# Interpreting multi-trait PRS output

This guide walks through the files in `results/`, explains what each column means, and lists the most common ways a PRS can be over-interpreted.

## What a PRS represents

A polygenic risk score is the weighted sum of per-allele dosages, where the weights come from a published GWAS. It captures the **additive, common-variant, population-scale** genetic contribution to a trait — and only that. It excludes:

- Rare variants (typically MAF < 0.01 in the GWAS panel)
- Non-additive effects (dominance, epistasis)
- Gene–environment interactions
- Structural variants
- Mitochondrial and Y-chromosome variation in most scores

A PRS that explains 8% of phenotypic variance is doing well by current standards. Even an extremely strong PRS leaves the majority of variation unaccounted for.

## Z-score and percentile

After scoring, the raw PRS is z-scored to mean 0, SD 1 across the scored cohort, and percentile-ranked. Quick reading:

- `prs_zscore = 0` — average within the scored cohort.
- `prs_zscore > 1.96` — top ~2.5% (95th percentile).
- `prs_zscore < -1.96` — bottom ~2.5% (5th percentile).
- `prs_percentile = 80` — your z is at the 80th percentile of the scored cohort.

**Pitfall.** The z-score is relative to whichever cohort is scored. Score 100 EUR individuals against 1000 Genomes EUR-only reference and the same individual will get a different percentile than if scored against the full multi-ancestry panel. Always quote the comparator.

## Reading `combined_prs_scores.csv`

| Column | Meaning |
|---|---|
| `IID`, `FID` | Sample IDs |
| `population`, `super_population` | 1000 Genomes labels (NA if you supplied your own genotypes without labels) |
| `prs_<TRAIT>` | Z-scored PRS for that trait |
| `composite_risk` | Mean of all `prs_<TRAIT>` columns — a rough domain summary |
| `composite_percentile` | Percentile rank of the composite |

The composite is a hint, not a clinical score: it treats all traits equally and does not correct for the inter-trait correlation. Use it for ranking, not for treatment decisions.

## Reading `prs_correlation_matrix.csv`

Pearson r between the z-scored PRS of every trait pair. Read this as a map of **shared genetic architecture** (pleiotropy), not as a phenotypic correlation:

| r range | Reading |
|---|---|
| > 0.3 | Substantial shared variants in the same direction (e.g. LDL and CAD) |
| 0.1–0.3 | Modest sharing; biologically plausible neighbours |
| Near 0 | Largely independent polygenic architectures |
| < 0 | Variants that raise one trait tend to lower the other |

A surprisingly low correlation between traits you "expect" to share genetics is more often a low-match-rate problem than a biological discovery — check `match_reports.csv` before reaching for an explanation.

## Reading `match_reports.csv`

| Step | Meaning |
|---|---|
| Input weights | Number of variants in the downloaded scoring file |
| Matched to genotypes | Number that found a chr:pos hit in the target with a compatible allele |
| Unmatched | Difference; will not contribute to the PRS |

A match rate below 50% usually means a genome-build mismatch or chromosome-naming mismatch (`chr1` vs `1`). Below 10% is almost always one of those two. Above 80% is the target.

## Reading `population_summary.csv`

Per-trait, per-super-population means and standard deviations of z-scored PRS, with a composite row at the end.

**Critical caveat.** A non-zero mean for a super-population is a feature of how PRSes propagate across ancestries, not a measurement of "average genetic risk" in that population. The cross-ancestry difference reflects allele frequency drift, LD pattern differences, GWAS discovery in mostly-European samples, and array ascertainment bias — not biological risk differences. Reporters who treat between-population means as risk estimates are misreading the output.

The right way to use this table is **within-ancestry** — to identify outliers inside a specific super-population, or to detect a population-stratification problem in the target sample.

## Reading the dashboard plots

**Correlation heatmap** (`dashboard_correlation_matrix.png`). Red blocks of high positive r between adjacent traits reveal pleiotropic clusters. A diagonal of 1s confirms the trait order matches the data.

**Composite risk distribution** (`dashboard_composite_risk.png`). Density plot of the composite z by super-population. Use this to check that no population is wildly off-centre (suggesting a labelling or ancestry-mismatch issue).

**Population × trait heatmap** (`dashboard_population_heatmap.png`). Mean z per cell. Read down a column to see how a single trait is distributed across populations; read across a row to see whether one population is consistently high or low across traits (almost always a methodological artefact, not biology).

## Common interpretation pitfalls

**Cross-ancestry PRS comparison.** PRSes trained in EUR cohorts have 2–5× lower predictive accuracy in non-EUR groups, with population-specific bias and variance shifts. Do not use the same percentile cutoff across ancestries to define "high risk."

**Treating PRS as diagnostic.** A 95th-percentile PRS for CAD does not mean a 95% chance of CAD. The lifetime absolute risk depends on age, sex, classical risk factors, and ancestry-specific incidence. Always combine with clinical risk factors.

**Composite over-interpretation.** A high composite z-score with one very-high trait and four near-zero traits is fundamentally different from a uniform elevation. Look at the components.

**Reporting raw beta.** The raw weighted sum has no natural unit; only z-scores and percentiles are interpretable. The `prs_raw` column is kept for downstream re-standardisation.

**Mistaking match-rate problems for biology.** Always check `match_reports.csv` before drawing conclusions from a surprising PRS distribution.

**Winner's curse and over-fitting.** PRS performance on validation cohorts that overlap the training GWAS will be inflated. Treat any published R² with skepticism unless it comes from a held-out cohort.

## Clinical translation

The current consensus framework (Wand et al., 2021):

1. **State the source population.** PRS performance does not generalise outside it.
2. **Quote relative risk, not absolute risk.** Per-SD odds ratios from validation cohorts are the right unit.
3. **Report the discrimination metric.** AUC for binary outcomes, R² for continuous, in held-out cohorts.
4. **Disclose the score ID** and its publication.
5. **Combine with classical predictors** for any clinical decision.

The PRS Reporting Standards (PRS-RS) checklist is worth running through before publication.

## When to suspect the analysis went wrong

| Symptom | Likely cause |
|---|---|
| All traits have identical PRS distributions | Same scoring file applied accidentally to every trait |
| Match rate < 30% for every trait | Genome-build or chromosome-naming mismatch |
| Composite z is exactly 0 for everyone | One trait's PRS is constant — usually because every variant was unmatched |
| One population sits 2+ SDs from the others on every trait | Reference-panel ancestry labels are mis-joined to the genotype IDs |
| Correlations are all near zero or all near one | Z-scoring failed (all NA?), or all traits used the same weights |

When in doubt, reload, re-score, and recompare.
