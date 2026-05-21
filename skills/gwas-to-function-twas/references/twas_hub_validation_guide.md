# Validating against the TWAS Hub

The TWAS Hub (<https://twas-hub.org/>) hosts pre-computed FUSION TWAS results across GTEx tissues for a large catalogue of complex traits. For well-studied phenotypes, this is the cheapest sanity check on your own pipeline: if your top hits do not appear in the Hub's results for the same trait + tissue, suspect either a tooling bug or a divergence in QC.

## What the Hub publishes

For each trait, the Hub provides:

- A per-tissue TWAS table (`/data/<tissue>.txt`) — Gene, Chromosome, position, TWAS.Z, TWAS.P, best model, n-SNPs.
- A joint and conditional analysis around each lead locus.
- A coloc PP4 column from the FUSION-internal colocalisation step.

The Hub uses the same FUSION code and GTEx v7 weights, so for traits available there, your results should be statistically very close — not identical, because LD panels, GWAS versions, and harmonisation choices differ.

## Mapping your trait to a Hub slug

The Hub URL pattern is `https://twas-hub.org/trait/<slug>/`. The slug is the canonical machine-readable form of the trait name; examples:

| Trait | Slug |
|---|---|
| Coronary artery disease | coronary_artery_disease |
| Type 2 diabetes | type_2_diabetes |
| Body mass index | body_mass_index |
| Schizophrenia | schizophrenia |
| Alzheimer's disease | alzheimers_disease |

Browse the main page first; never invent a slug. If the trait is missing from the Hub, the validation step is unavailable.

## What the wrapper script reports

`validate_with_twas_hub.py` writes a CSV with one row per gene shared between your results and the Hub, plus a summary:

- **n_shared** — genes with TWAS results in both your run and the Hub.
- **sign_concordance** — fraction of shared genes where both Z-scores have the same sign.
- **both_sig** — fraction (or count) of shared genes significant in both at p < 0.05 (configurable).
- **sig_local / sig_hub** — per-side counts of nominally significant genes.

## Interpreting concordance

- **sign_concordance > 0.95** with **n_shared > 100** — pipelines agree. Report this in the write-up.
- **sign_concordance 0.80–0.95** — generally fine; expect some flips at marginally-significant genes. Inspect the top 5 disagreements by hand.
- **sign_concordance < 0.80** — something's off. Likely culprits: build mismatch, allele coding swap (`A1`/`A2` reversed), or substantively different GWAS (newer / different cohort).
- **n_shared < 30** — tissues differ between your run and the Hub, or your GWAS imputation panel differs significantly.

## When the Hub disagrees with you

1. Check the Hub publication / metadata to see which GWAS version was used. Different GWAS years can give different top hits; that is not a bug.
2. Confirm allele coding. Re-run `validate_gwas_sumstats.py` and write a short script that checks if flipping A1/A2 reverses the disagreement.
3. Inspect the LD reference panel. The Hub uses 1000 Genomes EUR; if your study population is non-EUR or you used a different panel, expect divergence at LD-mediated loci.
4. Confirm the GWAS lift was done correctly if you switched build.

## Validation as a publication aid

If the trait is in the Hub, always include a concordance table in the supplementary materials of any paper. Reviewers expect it. A common form:

> Concordance between our S-PrediXcan + COLOC pipeline and the TWAS Hub FUSION run for the same trait was 96.4 % over 4,128 shared genes; the four disagreements at GWS-corrected p included known LD-mediated loci (APOC1/APOE region for the LDL signal).

## When the Hub is unavailable

If your trait is not on the Hub, two fallback validations:

1. **Re-run with a different TWAS tool.** S-PrediXcan + FUSION concordance > 90% at the GWS-significant genes is a reasonable internal-replication metric.
2. **Re-run with a different LD reference / weight set.** Use UK Biobank-derived weights (when available) or eQTL Catalogue weights as orthogonal sources.

Both are more expensive than the Hub but plausible for novel traits.

## Caveat: Hub freshness

The TWAS Hub is occasionally updated. A trait you validated against last year may have a newer entry now. Re-validate annually for high-stakes targets, or pin the Hub version by date and quote it in the report.
