---
id: "skill_8c91a3f24b7d4c19b6e7f0a3d8e2c5719"
name: "genetic-target-hypothesis"
display-name: "Genetic Target Hypothesis Generator (rare-variant burden + multi-evidence)"
short-description: "Convert a disease or phenotype into a ranked list of drug-target hypotheses with therapeutic direction (inhibit vs activate) by combining UK Biobank-style rare-variant burden test results with Open Targets, GTEx, pathway, literature, and clinical-trial evidence. Use after variant calling and gene-level testing when you need named candidate targets, not loci."
category: "genetics"
keywords: "rare-variant burden, SKAT-O, GeneBass, UK Biobank, target prioritisation, drug discovery, therapeutic direction, Open Targets, GTEx, pathway enrichment, Bonferroni, Benjamini-Yekutieli FDR, locus-to-gene, tractability"
version: "1.0"
last-updated: "2026-05-21"
---

# Genetic Target Hypothesis Generator

Take a disease or phenotype and produce a ranked, annotated list of candidate drug targets backed by direct human genetic evidence. The skill starts from gene-level rare-variant burden test results (predicted loss-of-function and missense aggregations across ~500K exomes), assigns statistical tiers (Bonferroni, dependency-robust FDR, exploratory), infers a therapeutic direction from the burden effect sign, and decorates each candidate with translational layers: Open Targets constraint/tractability/drugs, tissue expression (GTEx + optional single-cell), pathway convergence, mouse knockout phenotypes, clinical-trial precedent, and literature.

The deliverable is a structured table of ranked targets with provenance plus an optional publication-quality PDF report. The skill is designed for early target identification in biopharma R&D and for academic effector-gene work that needs an honest confidence label per target.

## When to Use This Skill

OK Use when:
- You have a **named disease or quantitative phenotype** and want **candidate genes**, not loci
- You have access to **gene-level rare-variant burden test results** (a 500K-exome resource such as GeneBass, or your own equivalent SKAT-O/burden outputs) keyed on gene symbol and phenotype
- You want a **therapeutic direction** (inhibit vs activate) per candidate, derived from the burden effect sign
- You want to layer **Open Targets, GTEx, pathway, and literature** evidence over the genetic signal in a single ranked output
- You need **honest statistical tiering**: Bonferroni-significant, dependency-robust FDR-supported, and exploratory subsets reported separately
- The disease has a reasonable number of qualifying carriers (≥ 50 rare-variant carriers per gene is a practical floor; below that, single-variant GWAS is more informative)

❌ Do not use when:
- You only have **GWAS summary statistics** (common variants) — use [gwas-to-function-twas](../gwas-to-function-twas/) instead
- You need **per-variant annotation** of called variants — use [genetic-variant-annotation](../genetic-variant-annotation/)
- The phenotype is **not in your burden-test resource** — confirm phenotype availability before kicking off the pipeline
- You want **trans-ancestry fine-mapping** — outside scope; burden tests in the recommended resource are predominantly European-ancestry
- You expect **single-variant lead SNPs** rather than aggregated gene-level evidence
- Sample size for cases is < 1,000 — burden tests are severely underpowered

## Quick Start

End-to-end run for an obesity-style phenotype on a local data mount, expecting ~10 min of total runtime in full annotation mode:

```bash
cd skills/genetic-target-hypothesis

# 1. Extract significant genes (~30 s)
python scripts/extract_significant_genes.py \
    --data-dir ./burden_data \
    --phenotype "Body mass index (BMI)" \
    --discovery-threshold 1e-4 \
    --fdr-q-threshold 0.05 \
    --output runs/bmi/genebass_results.json

# 2. Annotate with Open Targets, expression, gene info, pathways
python scripts/query_opentargets.py \
    --input runs/bmi/genebass_results.json \
    --output runs/bmi/opentargets.json

python scripts/query_expression.py \
    --input runs/bmi/genebass_results.json \
    --phenotype "Body mass index (BMI)" \
    --output runs/bmi/expression.json

python scripts/pathway_enrichment.py \
    --genebass runs/bmi/genebass_results.json \
    --opentargets runs/bmi/opentargets.json \
    --output runs/bmi/pathways.json

# 3. Score and export
python scripts/confidence_scoring.py \
    --genebass runs/bmi/genebass_results.json \
    --opentargets runs/bmi/opentargets.json \
    --expression runs/bmi/expression.json \
    --pathways runs/bmi/pathways.json \
    --output runs/bmi/scores.json

python scripts/export_csvs.py \
    --scores runs/bmi/scores.json \
    --output-prefix runs/bmi/bmi
```

Expected outputs for BMI: top targets cluster around hypothalamic appetite regulation (MC4R-style activation candidates) and GPCRs with novel inhibition signal, with `~25–50` genes carried forward into HIGH/MEDIUM priority tiers.

## Installation

The pipeline is pure Python with a small set of well-known dependencies. No paid services. Open Targets, GTEx, mygene.info, ClinicalTrials.gov, and ARCHS4 are free public APIs.

| Component | Version | Licence | Commercial use | Install |
|---|---|---|---|---|
| Python | ≥ 3.10 | PSF | Permitted | system / conda |
| pandas | ≥ 2.0 | BSD-3 | Permitted | `pip install pandas` |
| numpy | ≥ 1.24 | BSD-3 | Permitted | `pip install numpy` |
| pyarrow | ≥ 12 | Apache-2.0 | Permitted | `pip install pyarrow` |
| requests | ≥ 2.31 | Apache-2.0 | Permitted | `pip install requests` |
| gseapy (optional) | ≥ 1.1 | MIT | Permitted | `pip install gseapy` |
| matplotlib (for figures) | ≥ 3.7 | matplotlib | Permitted | `pip install matplotlib` |
| reportlab (for PDF) | ≥ 4.0 | BSD-3 | Permitted | `pip install reportlab` |

Bootstrap:

```bash
pip install "pandas>=2.0" "numpy>=1.24" "pyarrow>=12" "requests>=2.31" \
    gseapy matplotlib "reportlab>=4.0"
```

## Inputs

**Required:**

- **Burden test results** — a pair of files containing gene-level rare-variant burden statistics for predicted loss-of-function (pLoF) and missense / low-confidence-LoF variant classes. Each row must carry at minimum: `gene` (HGNC symbol), `pheno_description` (or equivalent phenotype identifier), `Pvalue` (or `Pvalue_Burden`), `BETA_Burden`, `SE_Burden`, and `annotation` (pLoF vs missense|LC). A pre-filtered parquet partition keyed by phenotype is strongly recommended (see `references/data-preparation.md`).
- **Phenotype name** — the disease or quantitative trait. The skill performs case-insensitive substring + token-overlap matching against the resource's phenotype index. If the user names something that maps to multiple phenotypes (e.g. "diabetes" → Type 1, Type 2, Gestational), the agent must surface the top-5 candidates for confirmation before running.

**Optional but recommended:**

- **Phenotype group** — for diseases best modelled as a family of related traits (e.g. BMI, weight, weight adjusted for height, obesity ICD code), pass a comma-separated list. The pipeline deduplicates per gene and keeps the strongest signal, which improves pathway-enrichment power.
- **Disease-relevant tissues** — a hint list (e.g. `adipose,hypothalamus,liver`) used to bold-highlight tissues in the expression heatmap and to weight the tissue component of the score.
- **Custom annotation toggles** — `--no-extended-annotations` skips the optional locus-to-gene, eQTL, and published-TWAS layers for a ~3 min speed-up; `--core-only` skips all annotation layers and runs the pure-genetics rank.

**Reference resources used (all free):**

- Open Targets Platform v4 GraphQL API
- GTEx Portal v2 REST API
- mygene.info REST API (batch endpoint)
- UniProt + NCBI Gene (fallback for full gene function text)
- ClinicalTrials.gov v2 REST API
- ARCHS4 (supplementary RNA-seq tissue expression)
- Optional: Open Targets Locus-to-Gene, eQTL Catalogue, TWAS Atlas

## Outputs

| File | Format | Contents |
|---|---|---|
| `genebass_results.json` | JSON | Per-gene burden records, significance tiers, pLoF↔missense concordance |
| `opentargets.json` | JSON | Per-gene Open Targets annotations: constraint, tractability, pathways, mouse knockouts, drugs, direction |
| `expression.json` | JSON | Per-gene tissue expression (GTEx tau and top tissues, ARCHS4 supplement, optional single-cell) |
| `pathways.json` | JSON | Over-representation analysis (ORA) results + mechanism clusters |
| `geneinfo.json` | JSON | Gene names, full function text (UniProt with NCBI fallback), clinical trial counts |
| `literature.json` (optional, agent-written) | JSON | Per-gene publication counts and top papers |
| `scores.json` | JSON | Final ranked scores with rank-driving and annotation-only components |
| `{base}_targets.csv` | CSV | Per-gene tidy table — gene, direction, score, tier, p-value, BETA, drugs, tissues |
| `{base}_scoring_breakdown.csv` | CSV | Component-by-component scoring trace |
| `{base}_validation_analysis.csv` | CSV | Drug / trial counts, evidence class, concordance |
| `therapeutic_hypothesis_report.pdf` | PDF | Optional publication-quality multi-section report with gene cards |
| `landscape_table_all_genes.pdf` | PDF | Landscape reference table of every discovery-tier gene |

`scores.json` plus the `*_targets.csv` are the canonical hand-off for any downstream pathway, structure, or literature follow-up.

## Clarification Questions

`⚠️ CRITICAL: ASK THIS FIRST`

**Q1. What disease or phenotype are we analysing, and is it actually represented in the burden test resource?**
The single most common failure is a phenotype name that does not match any entry in the resource's phenotype index. Open the index (`burden_data/phenotype_index.json` or equivalent), do a case-insensitive substring + token match against the user's wording, and surface the top-5 candidate phenotype names with their case counts. If a single phenotype matches unambiguously, proceed. If multiple plausible matches exist (e.g. "diabetes" → Type 1 / Type 2 / Gestational), require the user to pick.

Then:

**Q2.** Single phenotype or **phenotype group** (related traits combined for power)? Curated groups for common diseases (BMI/obesity, type 2 diabetes, cholesterol/lipids, blood pressure, kidney function, etc.) generally produce stronger ORA pathway enrichment. The agent should propose a group when the user's wording is plural ("metabolic syndrome", "lipid traits") or maps to multiple related entries.

**Q3.** Run mode — **core ranking** (fastest, GeneBass-style genetics only with ORA pathways) or **full annotation** (default, adds Open Targets, expression, gene info, clinical trials, optional extended layers)? Core ranking finishes in ~2 min, full annotation in ~10 min including extended layers.

**Q4.** Discovery and FDR thresholds (defaults usually fine): raw `p < 1e-4` for the exploratory discovery tier, Benjamini-Yekutieli q < 0.05 for the dependency-robust FDR-supported tier, family-wise Bonferroni for the strict tier. Override only if the user has a stated reason (e.g. internal pre-clinical screen at `q < 0.10`).

**Q5.** Do you want **literature retrieval** included? Adds a 0.05-weight component to the score and populates literature citations in the gene cards. The retrieval step is agent-executed (use whatever paper-search capability is available — PubMed esearch, host-platform literature skill, etc.) and writes `literature.json` between extraction and scoring. Without it, `literature_support = 0` for every gene and the rest of the report is unaffected.

**Q6.** Output requirements — CSV+JSON only, or also the **PDF report**? The PDF is the default headline deliverable; CSVs are the canonical machine-readable hand-off.

## Standard Workflow

The workflow is a six-phase chain. Run the scripts as functions; do not inline the API logic.

**Phase 1 — Phenotype resolution and gene extraction.** `extract_significant_genes.py` loads the pLoF and missense burden parquet for the matched phenotype, applies the discovery threshold (default raw `p < 1e-4`), computes a strict family-wise Bonferroni threshold and a Benjamini-Yekutieli FDR threshold across the tested gene set, deduplicates per gene per annotation type (keeping lowest p), and classifies a preliminary direction from the BETA sign. Output: `genebass_results.json` with `genes[]`, `significance_thresholds`, and `concordance[]`.

**Phase 2 — Direction interpretation.** Read `references/beta-interpretation.md`. The pLoF effect sign is the primary direction signal — BETA < 0 means losing function reduces the phenotype, so therapeutic inhibition is hypothesised; BETA > 0 means losing function increases the phenotype, so activation/agonism is hypothesised. Missense aggregates are "directionally suggestive" with concordance against pLoF acting as the confirmation signal.

**Phase 3 — Translational annotation.** Three parallel scripts:
- `query_opentargets.py` — for every candidate gene, runs a single comprehensive GraphQL query against Open Targets Platform that returns genetic constraint (LoF observed/expected ratio), tractability per modality (small molecule, antibody, PROTAC, other), Reactome pathway memberships, mouse knockout phenotypes, and known drugs with actionType plus disease and phase. See `references/opentargets-graphql.md`.
- `query_expression.py` — GTEx v8 median TPM across ~54 tissues, tau specificity index, top tissues; optional ARCHS4 supplement; optional single-cell when CellxGene Census is installed.
- `query_gene_info.py` — mygene.info batch query for gene names, UniProt accession, and full function text, with UniProt and NCBI Gene as fallback chains; ClinicalTrials.gov for relevant trials by phase, status, and condition.

**Phase 4 — Pathway enrichment.** `pathway_enrichment.py` runs over-representation analysis via gseapy/Enrichr split by direction (inhibit vs activate gene sets), aggregates Reactome top-level categories from the Open Targets output, and produces union-find mechanism clusters. The ORA `enriched_pathways[]` is the only place with proper statistics — the aggregated membership view is for the methods section only.

**Phase 5 — Scoring.** `confidence_scoring.py` computes a GeneBass-first score from four rank-driving components — p-value strength (weight 0.35), effect size (0.25), variant-class support (0.25), and pathway convergence (0.15) — plus a small Open Targets direction-concordance bonus (0.05). Eleven additional annotation-only components (tractability, LoF tolerance, tissue expression, mouse phenotypes, clinical validation, locus-to-gene, eQTL, literature, etc.) are computed and reported as evidence, but do not drive the rank. Priority tiers are HIGH (score ≥ 0.65), MEDIUM (≥ 0.40), and LOW.

**Phase 6 — Export and (optional) reporting.** `export_csvs.py` writes the three companion CSVs with `*_display` columns pre-formatted for downstream report rendering. If a PDF is requested, `generate_report_data.py` merges every artefact into a single `report_data.json` and `generate_report.py` runs the ReportLab pipeline. The PDF is rendered deterministically by the script — do not author ReportLab code inline.

`run_pipeline.py` wraps Phases 1–6 in a single command with `--core-only`, `--no-extended-annotations`, `--resume-from-extract`, and `--work-dir` flags. For agent-driven runs that include literature retrieval, the canonical pattern is: (1) run `extract_significant_genes.py`, (2) have the agent populate `literature.json` for the top-25-by-p-value genes, (3) `run_pipeline.py --resume-from-extract` to pick up the literature signal in scoring.

## When Scripts Fail

1. **Fix and retry (~85%)** — phenotype name mismatch (rerun with the exact match from the index), missing Python package (`pip install`), API rate-limit hit (the scripts retry up to 3× with exponential backoff; if still failing, re-run after a few minutes).
2. **Modify the script (~10%)** — to point at a different burden-test resource layout, edit the `DATASET_LAYOUT` block at the top of `genebass_io.py`. To add a new disease-tissue mapping, append to `DISEASE_TISSUE_MAP` in `confidence_scoring.py`. Document the change.
3. **Use as reference (~4%)** — for an unusual annotation source (e.g. an in-house pathway database), read `pathway_enrichment.py` to learn the IO and scoring pattern, then write a thin adapter.
4. **Write from scratch (~1%)** — only when an entire phase needs a different toolchain (e.g. swapping burden tests for SAIGE single-variant testing — that is a different skill, not a modification).

⚠️ **Do not** silently invent literature entries, novel-target labels, or rank citations. The score model is intentionally GeneBass-first; layering hallucinated "context" on top defeats the purpose. See `references/regression-guards.md` for the full list of past failure modes.

## Decision Points

| Decision | Default | Override when |
|---|---|---|
| Discovery threshold | raw `p < 1e-4` | Internal screen for a well-powered phenotype: `p < 1e-5`; ultra-rare disease with few cases: `p < 1e-3` and label results as exploratory |
| FDR method | Benjamini-Yekutieli `q < 0.05` (dependency-robust) | Strict family-wise: Bonferroni only. Never use Benjamini-Hochberg here — gene-level tests are correlated by variant overlap and shared exons |
| Phenotype scope | Single phenotype | Use a curated group for related traits to gain ORA power |
| Annotation mode | Full annotation | `--core-only` for rapid iteration across many phenotypes; `--no-extended-annotations` for medium-speed runs that still include Open Targets + expression |
| Direction signal | pLoF BETA sign | Trust missense direction only when concordant with pLoF |
| Score model | GeneBass-first (genetics dominates rank) | Do not rebalance toward annotation-heavy scoring — that is exactly the failure mode the model is designed against |
| Tractability weighting | Annotation-only (no rank impact) | Same — do not promote tractability to a rank-driving component without an explicit decision |
| Number of gene cards in PDF | ≥ 25 (or all HIGH-priority genes if fewer than 25 HIGH exist, whichever is larger) | Quick-look brief: top 10 only — document explicitly |
| Disease-tissue map | Built-in (`confidence_scoring.DISEASE_TISSUE_MAP`) | Custom tissues: pass `--disease-tissues` with comma-separated keywords |
| Literature retrieval | On (agent-executed) | Off when no paper-search capability is available — score model carries on with `literature_support = 0` |

## Common Issues

| Issue | Cause | Solution |
|---|---|---|
| `phenotype not found in index` | User wording doesn't match any entry | Open `phenotype_index.json`, surface top-5 fuzzy matches, ask user to pick the exact match string and rerun with `--phenotype "<exact name>"` |
| Empty gene list at discovery threshold | Phenotype is underpowered, or the wrong filter file was loaded | Confirm cases > 1,000; relax to `--discovery-threshold 1e-3` only as an exploratory pass and label results accordingly |
| All directions look "discordant" between pLoF and missense | Missense aggregates dominated by one or two gain-of-function variants | Drop missense for that gene and rely on pLoF; flag in the gene card; do not unilaterally flip the predicted direction |
| Open Targets returns nothing for a gene | Symbol uses a non-canonical alias | Pre-resolve with mygene.info to the HGNC-approved symbol before the GraphQL call; `query_opentargets.py` already handles this — check the alias log |
| GraphQL `errors: rate limit exceeded` | More than ~2 req/s sustained | The script applies a 0.2s delay with retry; if still failing, reduce `_concurrent.parallel_map` workers from 4 → 2 |
| `pyarrow.lib.ArrowInvalid: parquet partition not found` | Phenotype index out of sync with parquet directory | Re-run `split_genebass_by_phenotype.py` to regenerate the phenotype-partitioned parquet and refresh the index |
| GTEx API 504 / timeout | GTEx Portal is intermittently slow | The script retries; if it persists, drop to `--no-gtex` and rely on ARCHS4 for tissue context — note degradation in the report |
| ORA returns zero enriched pathways | Small gene set, or no library matches | Render "No pathways reached adj p < 0.05" — do not substitute narrative-authored themes in the Results section; curated themes belong in the Discussion only |
| `n_publications: 0` for a well-known gene | Rate-limited or never queried | Retry the literature query 3× with backoff (5s → 15s → 45s). If all 3 attempts fail, mark as `rate_limited_3x` rather than zero |
| Scoring picks a tractability-heavy gene over a strong genetic hit | Score weights misread or modified | Verify weights in `confidence_scoring.CORE_WEIGHTS` and `ANNOTATION_WEIGHTS`. Annotation components must remain in the annotation pool, not the rank-driving pool |
| Gene card shows truncated `function...` with ellipsis | Upstream UniProt or NCBI text was pre-truncated | `generate_report_data.py` strips trailing ellipsis; if the upstream payload itself contains `...`, refetch with a higher length cap |
| PDF report renderer fails with LayoutError | An embedded image exceeds the max height | `generate_report.py` enforces `MAX_IMG_HEIGHT = 580pt`; do not override. Resize the offending figure source |
| Burden test sign convention disagrees with documentation | Some pipelines report the alternate-allele effect; others the reference | Verify the convention in the source dataset's README. The skill assumes BETA = effect of the burden-aggregated rare-variant load on the phenotype |
| Multi-phenotype dedup keeps the wrong representative | Two related phenotypes have similar p but opposite directions | The dedup keeps lowest p; if directions disagree, flag for review rather than auto-collapsing |

## Best Practices

- **Always run with both pLoF and missense burden files.** Concordance across the two annotation classes is the strongest within-resource validation signal you have.
- **Report all three statistical tiers, not just Bonferroni.** Bonferroni is too strict for early target identification; FDR-supported (dependency-robust) and exploratory tiers carry useful genes. Label every claim with its tier.
- **Direction is a hypothesis, not a fact.** State explicitly that BETA-derived direction is hypothesised; corroborate with Open Targets drug actionType and OT genetic evidence wherever available.
- **Layer genetic > drug > expression > literature.** The rank should be driven by genetic evidence. Drug precedent and expression context should populate the gene card, not rewrite the rank.
- **Do not over-interpret missense direction.** Missense aggregates are noisy; flag them as directionally suggestive and require pLoF concordance for high confidence.
- **Phenotype groups beat single phenotypes for pathway enrichment** when the underlying biology is plausibly shared (e.g. BMI variants and waist-hip-ratio variants overlap substantially).
- **Cache the phenotype-partitioned parquet.** The full pickle files are multi-GB and slow; the parquet conversion is a one-time step that reduces per-run IO to seconds.
- **Pre-flight the literature step.** If you don't have a working paper-search capability in the host environment, omit the literature retrieval cleanly rather than fabricating it.
- **Save every JSON artefact.** Each step produces a self-contained JSON that downstream consumers (PDF, dashboards, sub-skills) reuse — do not delete intermediates.
- **Cite specific PMIDs in every quantitative narrative claim.** Carrier frequency, drug phase, weight-loss percentage etc. must carry an inline `[PMID:...]` that resolves into the references list.

## Suggested Next Steps

- **Variant-level annotation** of the carrier variants underlying each top gene → [genetic-variant-annotation](../genetic-variant-annotation/) for consequence, ClinVar significance, gnomAD frequencies, and CADD/REVEL prioritisation.
- **GWAS triangulation** for common-variant evidence of the same gene → [gwas-to-function-twas](../gwas-to-function-twas/) for TWAS, colocalisation, and cis-MR confirmation.
- **Causal inference between traits** that share a mechanism with the target → [mendelian-randomization-twosamplemr](../mendelian-randomization-twosamplemr/) to test whether the gene's apparent phenotype effect is causal.
- **Polygenic risk stratification** of cohorts likely to benefit from the candidate → [polygenic-risk-score-prs-catalog](../polygenic-risk-score-prs-catalog/).
- **Pathway and functional enrichment** of the surviving gene set against an external compendium for cross-validation of the in-skill ORA.

## Related Skills

- [genetic-variant-annotation](../genetic-variant-annotation/) — Per-variant functional context (VEP / SnpEff, ClinVar, CADD).
- [gwas-to-function-twas](../gwas-to-function-twas/) — Move from GWAS summary statistics to effector genes via TWAS, COLOC, and MR.
- [mendelian-randomization-twosamplemr](../mendelian-randomization-twosamplemr/) — Causal inference between two traits using genetic instruments.
- [polygenic-risk-score-prs-catalog](../polygenic-risk-score-prs-catalog/) — Individual-level risk prediction.
- [functional-enrichment-from-degs](../functional-enrichment-from-degs/) — Pathway enrichment on any gene list.

## References

### Files in `references/`

- `beta-interpretation.md` — Burden BETA sign → therapeutic direction logic; missense vs pLoF confidence; concordance table.
- `opentargets-graphql.md` — GraphQL query templates for Open Targets Platform, with example variables and field interpretation.
- `regression-guards.md` — Catalogue of past failure modes (hallucinated novel targets, missing tier labels, score-component misclassification) and the rules that prevent them.

### Primary citations

- Karczewski KJ, et al. (2022). Systematic single-variant and gene-based association testing of thousands of phenotypes in 394,841 UK Biobank exomes — GeneBass. *Cell Genom* 2:100168. [doi:10.1016/j.xgen.2022.100168](https://doi.org/10.1016/j.xgen.2022.100168)
- Lee S, et al. (2012). Optimal unified approach for rare-variant association testing — SKAT-O. *Am J Hum Genet* 91:224–237. [doi:10.1016/j.ajhg.2012.06.007](https://doi.org/10.1016/j.ajhg.2012.06.007)
- Benjamini Y, Yekutieli D (2001). The control of the false discovery rate in multiple testing under dependency. *Ann Stat* 29:1165–1188. [doi:10.1214/aos/1013699998](https://doi.org/10.1214/aos/1013699998)
- Karczewski KJ, et al. (2020). The mutational constraint spectrum quantified from variation in 141,456 humans — gnomAD. *Nature* 581:434–443. [doi:10.1038/s41586-020-2308-7](https://doi.org/10.1038/s41586-020-2308-7)
- Mountjoy E, et al. (2021). An open approach to systematically prioritize causal variants and genes at all published human GWAS loci — Open Targets Genetics. *Nat Genet* 53:1527–1533. [doi:10.1038/s41588-021-00945-5](https://doi.org/10.1038/s41588-021-00945-5)
- Ochoa D, et al. (2023). The next-generation Open Targets Platform. *Nucleic Acids Res* 51:D1353–D1359. [doi:10.1093/nar/gkac1046](https://doi.org/10.1093/nar/gkac1046)
- GTEx Consortium (2020). The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 369:1318–1330. [doi:10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776)
- Yanai I, et al. (2005). Genome-wide midrange transcription profiles reveal expression level relationships in human tissue specification — tau index. *Bioinformatics* 21:650–659. [doi:10.1093/bioinformatics/bti042](https://doi.org/10.1093/bioinformatics/bti042)
- Kuleshov MV, et al. (2016). Enrichr: a comprehensive gene set enrichment analysis web server 2016 update. *Nucleic Acids Res* 44:W90–W97. [doi:10.1093/nar/gkw377](https://doi.org/10.1093/nar/gkw377)

### Online resources

- Open Targets Platform: <https://platform.opentargets.org/>
- Open Targets Genetics Portal: <https://genetics.opentargets.org/>
- GTEx Portal: <https://gtexportal.org/>
- mygene.info: <https://mygene.info/>
- ClinicalTrials.gov: <https://clinicaltrials.gov/>
- gnomAD: <https://gnomad.broadinstitute.org/>
- Reactome: <https://reactome.org/>
- ARCHS4: <https://maayanlab.cloud/archs4/>
