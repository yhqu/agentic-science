# Working with the PGS Catalog

The [PGS Catalog](https://www.pgscatalog.org/) is an EBI-curated, open-access registry of published polygenic scores. It is the most efficient route to a PRS when somebody else has already done the model-fitting work for your trait of interest.

This guide covers how to find the right score, what the scoring file format looks like, and what to do when the download fails.

## What the catalog contains

- 5,000+ scoring files spanning hundreds of complex traits and diseases
- Harmonised weights mapped to both GRCh37 and GRCh38, with rsID, chr:pos, and allele coding consistent across builds
- Metadata for every score: source publication, scoring method, training cohort size and ancestry, validation cohorts, and performance metrics
- REST API for programmatic discovery
- Bulk FTP at <https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/> for the harmonised scoring files

## Finding a score

Two routes: the web interface for browsing, or the REST API via the `search_pgs_catalog()` helper. The helper hits two endpoints in sequence — `/rest/trait/search?term=...` to map the human trait name to a list of associated PGS IDs, then `/rest/score/<id>` per ID for the metadata table. It caps at 20 score lookups per call to stay polite to the API.

```r
source("scripts/load_pgs_weights.R")
scores <- search_pgs_catalog("type 2 diabetes")
head(scores)
```

The returned data frame has `pgs_id`, `name`, `trait`, `variants`, `method`, `genome_build`, and `publication`.

## Choosing among multiple scores

Most well-studied traits have several PGS IDs. When picking one:

| Criterion | Notes |
|---|---|
| **Discovery sample size** | Bigger GWAS generally yields a stronger PRS. Check `score_meta$samples_variants` for the training N. |
| **Method** | Bayesian (LDpred2, PRS-CS, SBayesR) > C+T (clumping + thresholding) for most polygenic traits. The `method_name` field discloses this. |
| **Validation** | Look for scores that report a held-out validation R² or AUC in the publication. |
| **Ancestry composition** | Trans-ancestry scores often transport better than EUR-only scores, but most catalogue entries are EUR-trained — accept the limitation rather than over-interpret cross-ancestry results. |
| **Recency** | Newer scores benefit from larger GWAS and improved methods, but very recent additions may not yet have independent validation. |
| **Variant count** | More variants is not automatically better; high-coverage scores can over-fit. Compare R² where reported. |

## PGS ID format

- Six-digit, zero-padded after the `PGS` prefix: `PGS000018`, `PGS000299`, `PGS003725`.
- Numbers are assigned sequentially at deposition; higher numbers indicate later submissions.
- Each ID is tied to a single publication. A re-analysis of the same trait by a different group will get a new ID, not a new version of the existing one.

## Harmonised scoring file format

Each score is published as `PGSxxxxx_hmPOS_GRCh37.txt.gz` (or `GRCh38`) under `…/scores/PGSxxxxx/ScoringFiles/Harmonized/` on EBI FTP. Files are gzipped, tab-separated, and start with a `#`-prefixed header block describing the score, its publication, and the variant count.

Typical body columns:

| Column | Meaning |
|---|---|
| `hm_chr` / `chr_name` | Chromosome, harmonised |
| `hm_pos` / `chr_position` | Position, harmonised to the requested build |
| `hm_rsID` / `rsID` | rsID (best-effort) |
| `effect_allele` | Allele to which the weight applies |
| `other_allele` | Reference allele |
| `effect_weight` | Per-allele weight; log-OR for binary traits, beta for continuous |
| `allelefrequency_effect` | Effect-allele frequency (sometimes absent) |

The `download_pgs_weights()` helper auto-detects the number of `#` lines, parses with `data.table::fread`, normalises the column names to `chr`, `pos`, `effect_allele`, `other_allele`, `weight`, `rsid`, `eaf`, and drops rows with missing chr/pos/weight.

## REST API

| Endpoint | Purpose |
|---|---|
| `GET https://www.pgscatalog.org/rest/score/<pgs_id>` | Score metadata |
| `GET https://www.pgscatalog.org/rest/trait/search?term=<query>` | Trait-to-score lookup |
| `GET https://www.pgscatalog.org/rest/publication/<pmid>` | Publication-level metadata |

Be polite: cache responses, batch requests, and never make rapid sequential calls in tight loops. The `search_pgs_catalog()` helper caps its lookups at 20.

## The cardiometabolic demo panel

The bundled demo scores five traits with mature, well-cited PGS IDs:

| Short | Trait | PGS ID | Source |
|---|---|---|---|
| CAD | Coronary artery disease | PGS000018 | Khera et al. 2018, *Nat Genet* |
| T2D | Type 2 diabetes | PGS000014 | Mahajan et al. 2018, *Nat Genet* |
| LDL | LDL cholesterol | PGS000062 | Global Lipids Genetics Consortium |
| BMI | Body mass index | PGS000027 | Khera et al. 2019, *Cell* |
| SBP | Systolic blood pressure | PGS000299 | Evangelou et al. 2018, *Nat Genet* |

Each is a well-characterised score with published validation. If any ID becomes deprecated, replace it via `search_pgs_catalog("trait name")` and update `get_demo_traits()`.

## Download troubleshooting

| Symptom | Cause | Resolution |
|---|---|---|
| 404 from the FTP path | Score has no harmonised file for the requested build | Try the alternate build, or fall back to the raw scoring file at `…/ScoringFiles/PGSxxxxx.txt.gz` (different column names — manual handling required) |
| Timeout on download | Genome-wide scores can exceed 100 MB | `options(timeout = 1800)` and re-run |
| Empty file after download (size < 100 bytes) | Truncated transfer | The helper detects this and errors; rerun the step |
| Parse error after download | `#`-line count miscounted | The helper inspects the first 50 lines for `#`; if it gets it wrong, set `skip` manually in `data.table::fread()` |
| `jsonlite::fromJSON` 500 from REST | API rate limit or transient outage | Wait 30 s and retry |
| Variants in scoring file are all autosomes only | Most published scores omit chrX/Y — by design | Score chrX separately with a sex-aware GWAS if you need it |

## Citing a score

Always cite the publication, not just the catalog ID. The `score_meta$publication` field contains the first author, year, DOI, and PMID. Example:

> Coronary artery disease PRS (PGS000018; Khera et al., *Nature Genetics* 2018, doi:10.1038/s41588-018-0183-z) was applied to the target genotypes using `bigsnpr::big_prodVec` with chr:pos allele harmonisation against 1000 Genomes Phase 3 (GRCh37).

## Building your own PRS instead

The PGS Catalog covers published scores only. If your trait is unrepresented, or you want to apply a non-default LD reference, you need to build the score from raw GWAS summary statistics. Tools to consider:

- **LDpred2-auto** — Bayesian, self-tuned, included in `bigsnpr`.
- **PRS-CS** — Bayesian continuous shrinkage, Python.
- **SBayesR** — Bayesian, requires GCTB.
- **MegaPRS / PRS-CSx** — multi-ancestry Bayesian scores.

After building, you can deposit your score back to the PGS Catalog for community reuse.
