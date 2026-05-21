# Genetic Evidence Sources

What we query, why, and how to read the output.

## Why genetics matters for drug discovery

Drug targets with human genetic support are roughly 2× more likely to advance through clinical trials (Nelson et al. 2015; King et al. 2019). The skill builds a per-gene genetic score from five complementary sources:

1. **Open Targets** GWAS / ClinVar / gene burden — primary.
2. **GeneBass** UKB exome rare-variant burden.
3. **TWAS Atlas** — gene-level associations from transcriptome-wide studies.
4. **eQTL Catalogue** — tissue-aware cis-eQTLs.
5. **Open Targets L2G** — locus-to-gene mapping at GWAS loci.

## Open Targets (primary)

Public GraphQL API at <https://api.platform.opentargets.org/api/v4/graphql>. The skill queries:

- `target.tractability` — small molecule, antibody, PROTAC, oligonucleotide tractability buckets.
- `target.knownDrugs` — drugs that hit the target with clinical phase.
- `target.constraint` — gnomAD LOEUF, missense Z-scores.
- `disease.associatedTargets` with `datatypeScores` filtered to `genetic_association`, `rare_burden`, `known_drug`.

EFO IDs:

- Resolved automatically via `search` with the disease name.
- For SSc the canonical ID is `EFO_0000717` (Systemic Sclerosis).
- Always verify the resolved disease name in the log — disease ontologies have overlapping names.

Rate limits: respect ~ 1 request per second. The skill defaults to 0.5 s delay between requests.

## GeneBass (UKB exome rare burden)

Gene-level burden tests on ~ 281k UKB exomes (Karczewski et al. 2022). Endpoints:

- Gene × phenotype rare-variant burden p-values.
- Effect sizes and direction.
- Variant masks (pLoF, missense_lc, synonymous).

GeneBass requires:

- The disease is mapped to a UKB phenotype (not all are).
- The phenotype has enough cases for burden testing (~ 1000+).

Many rare diseases — SSc included — are not well-powered in UKB. The skill returns an empty DataFrame when the lookup fails, and the genetic-score reweights accordingly.

## TWAS Atlas

Aggregated transcriptome-wide association studies. The skill queries gene × disease at <https://www.twas-hub.org/>, returning:

- Tissue of the eQTL panel used.
- TWAS Z-score and p-value.
- Direction of effect.

TWAS is most informative when:

- The phenotype has well-powered GWAS summary statistics.
- The tissue panel matches the disease-relevant tissue.

For SSc, skin and dermal-fibroblast eQTL panels are most informative.

## eQTL Catalogue

EBI's harmonised eQTL collection (<https://www.ebi.ac.uk/eqtl/>). Same purpose as TWAS but at the variant level — cis-eQTLs colocalising with GWAS signals at the locus. The skill returns top tissue-eQTL hits per gene.

## Open Targets L2G

The "locus-to-gene" pipeline (Mountjoy et al. 2021) ranks candidate genes at each GWAS locus by integrating:

- Variant-to-gene functional features (CADD, GTEx, etc.).
- Pathway membership.
- Network proximity to disease genes.

The L2G score is a probability that a given gene is causal at a GWAS locus. > 0.5 is "high confidence."

## Per-source weighting

In the composite genetic score:

| Source                  | Weight |
| ----------------------- | ------ |
| Open Targets GWAS       | 0.45   |
| Open Targets burden     | 0.20   |
| TWAS Atlas              | 0.15   |
| eQTL Catalogue          | 0.10   |
| Open Targets L2G        | 0.10   |

Missing sources are dropped and weights are renormalised. This keeps the genetic score in [0, 1] regardless of API availability.

## Interpreting per-gene scores

- `genetic_score > 0.6` — strong human-genetic support.
- `genetic_score 0.3–0.6` — moderate; usually one strong source.
- `genetic_score < 0.3` — weak; consider as DE-derived evidence only.

The convergence bonus in target scoring rewards `genetic_score > 0` AND `de_score > 0` — even modest genetic support that aligns with transcriptomic evidence raises confidence.

## GWAS gene landscape

The `get_top_gwas_genes` + `assess_gwas_genes_in_adata` pair is separate from DE-derived target ranking. It maps the top genetic hits to cell-type expression and DE status:

- Many GWAS hits will not be in your DE-derived candidate list.
- Many GWAS hits will be expressed in cell types you might not have included in DE (e.g., immune genes when the DE focus is on fibroblasts).
- This bridges the often-disconnected immune vs stromal biology in autoimmune disease.

The PDF report should have a separate section for the GWAS gene landscape.

## Failure modes

- **API timeout:** built-in retry with backoff (3 attempts, exponential).
- **Disease not in Open Targets:** the EFO resolution returns the closest match. Verify the name in the log.
- **Mouse data:** Open Targets / GWAS catalog are human-only. Genetic evidence weight drops to 0 via adaptive reweighting.
- **Symbol resolution failure:** non-canonical aliases (e.g., MIRLET7BHG) may not resolve. Try the Ensembl ID or update to the HGNC current symbol.

## Citations

1. Ochoa D, Hercules A, Carmona M, et al. *The next-generation Open Targets Platform.* Nucleic Acids Res 51:D1302–D1310 (2023).
2. Karczewski KJ, Solomonson M, Chao KR, et al. *Systematic single-variant and gene-based association testing of 3,700 phenotypes in 281,852 UK Biobank exomes (GeneBass).* Cell Genomics 2:100168 (2022).
3. Mountjoy E, Schmidt EM, Carmona M, et al. *An open approach to systematically prioritize causal variants and genes at all GWAS loci (locus-to-gene).* Nat Genet 53:1527–1533 (2021).
4. Nelson MR, et al. *The support of human genetic evidence for approved drug indications.* Nat Genet 47:856–860 (2015).
5. King EA, Davis JW, Degner JF. *Are drug targets with genetic support twice as likely to be approved?* PLoS Genet 15:e1008489 (2019).
6. Carss KJ, et al. *Using human genetics to improve safety assessment of therapeutics.* Nat Rev Drug Discov 22:145–162 (2023).
