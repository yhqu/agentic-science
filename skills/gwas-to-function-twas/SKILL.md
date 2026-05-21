---
id: "skill_a58b3f1d01fe4110a282c9ed047288ef"
name: "gwas-to-function-twas"
display-name: "GWAS to function via TWAS, colocalisation, MR, and druggability"
short-description: "Move from genome-wide GWAS summary statistics to ranked, druggable target hypotheses by combining TWAS, colocalisation, Mendelian randomisation, and druggability scoring. Use when you need to convert non-coding GWAS signal into named genes with a therapeutic direction and supporting evidence."
category: "genetics"
keywords: "TWAS, S-PrediXcan, S-MultiXcan, FUSION, colocalisation, COLOC, Mendelian randomisation, druggability, GTEx, GWAS, therapeutic directionality, drug target discovery"
version: "1.0"
last-updated: "2026-05-20"
---

# GWAS to Function via TWAS

This skill takes you from a raw set of genome-wide GWAS summary statistics to a ranked list of drug-target hypotheses with a recommended therapeutic direction (inhibit vs activate) and a confidence label. The pipeline runs in four tiers:

1. **Basic TWAS** — gene-level association testing in disease-relevant tissues using S-PrediXcan (fast) or FUSION (comprehensive).
2. **+ Colocalisation (recommended baseline)** — filter LD artefacts with COLOC PP.H4 ≥ 0.8; up to half of TWAS hits are LD artefacts and should not survive this step.
3. **+ Mendelian randomisation** — cis-MR using eQTL-derived instruments for causal inference at each gene.
4. **+ Druggability scoring** — final target prioritisation against OpenTargets / DGIdb-style classifications, producing a publication-ready Excel workbook.

All four tiers share GWAS QC, tissue selection, and report generation. The skill is designed for biopharma target discovery and academic effector-gene workflows.

## When to Use This Skill

✅ **Use when:**
- You have **genome-wide GWAS summary statistics** (not just significant loci) with `SNP, CHR, BP, A1, A2, BETA, SE, P, N` columns
- The discovery GWAS has N > 5,000 (recommended > 10,000) and is at least nominally polygenic
- You want **effector genes**, not just lead SNPs, behind a GWAS signal
- You need a **therapeutic direction** (inhibit or activate) for each candidate gene
- You want to rank candidates by genetic evidence strength and druggability

❌ **Do not use when:**
- You only have significant-locus tables (no genome-wide stats) — TWAS needs the full set
- N < 5,000 — TWAS is severely underpowered
- Your trait has no GTEx-relevant tissues — use a non-GTEx weight set or another TWAS framework
- You want **per-variant** annotation, not gene-level association — use [genetic-variant-annotation](../genetic-variant-annotation/)
- You want raw causal estimation between two traits — use [mendelian-randomization-twosamplemr](../mendelian-randomization-twosamplemr/)
- You want **individual-level risk** prediction — use [polygenic-risk-score-prs-catalog](../polygenic-risk-score-prs-catalog/)

## Quick Start

Tier-2 (TWAS + COLOC) on a CAD example takes ~30 min on 16 GB RAM with pre-downloaded GTEx v8 MASHR weights:

```bash
cd skills/gwas-to-function-twas

# 1. QC + harmonise
python scripts/validate_gwas_sumstats.py \
    --gwas cad_sumstats.txt.gz --build GRCh37 \
    --min-n 5000 --output gwas_harmonized.txt

# 2. Pick tissues (biology-driven for CAD)
python scripts/select_reference_panel.py \
    --trait-category cardiovascular --top-n 5 \
    --output selected_tissues.txt

# 3. S-PrediXcan (fast)
python scripts/run_spredixxcan.py \
    --gwas gwas_harmonized.txt \
    --weights weights/GTEx_v8/ \
    --tissues selected_tissues.txt \
    --output-dir results/spredixxcan/

# 4. Colocalisation
python scripts/colocalization_analysis.py \
    --twas-results results/spredixxcan/significant.txt \
    --gwas gwas_harmonized.txt \
    --eqtl-dir eqtl_data/GTEx_v8/ \
    --tissue Artery_Coronary --pp4-threshold 0.8 \
    --output-dir results/coloc/

# 5. Plots and an Excel report
python scripts/plot_twas_results.py \
    --twas-results results/spredixxcan/Artery_Coronary.csv \
    --gwas gwas_harmonized.txt --output-dir figures/

python scripts/export_results.py \
    --twas-dir results/spredixxcan/ --coloc-dir results/coloc/ \
    --trait "Coronary Artery Disease" \
    --output reports/CAD_Target_Report.xlsx
```

## Installation

| Software | Version | License | Commercial use | Install |
|---|---|---|---|---|
| Python | ≥ 3.9 | PSF | Permitted | system / conda |
| pandas | ≥ 2.0 | BSD-3 | Permitted | `pip install pandas` |
| numpy | ≥ 1.24 | BSD-3 | Permitted | `pip install numpy` |
| scipy | ≥ 1.10 | BSD-3 | Permitted | `pip install scipy` |
| statsmodels | ≥ 0.14 | BSD-3 | Permitted | `pip install statsmodels` |
| MetaXcan / S-PrediXcan | latest | MIT | Permitted | `pip install metaxcan` |
| FUSION | latest | MIT | Permitted | <https://github.com/gusevlab/fusion_twas> |
| R | ≥ 4.0 | GPL-2 | Permitted | system (FUSION + COLOC) |
| R: `coloc` | ≥ 5.2 | GPL-3 | Permitted | `install.packages("coloc")` |
| matplotlib | ≥ 3.7 | matplotlib | Permitted | `pip install matplotlib` |
| openpyxl | ≥ 3.1 | MIT | Permitted | `pip install openpyxl` |

Bootstrap (Python side):

```bash
pip install "pandas>=2.0" "numpy>=1.24" "scipy>=1.10" statsmodels metaxcan \
    matplotlib openpyxl
```

For FUSION, see `references/installation-guide.md`. For LD reference panels, the FUSION-distributed 1000 Genomes EUR set is the most common choice; GTEx v8 MASHR weights ship via PredictDB (<https://predictdb.org/>).

## Inputs

**Required:**

- **GWAS summary statistics** — tab- or comma-delimited (`.gz` supported). Required columns:
  - `SNP` (rsID), `CHR`, `BP` (build 37 or 38 — declare it), `A1` (effect allele), `A2` (other allele), `BETA` (or `OR`), `SE`, `P`, `N`.
  - The skill uses `beta`, `se`, `pval`, `effect_allele`, `other_allele`, `maf` internally when MR is run; conversion is handled by `validate_gwas_sumstats.py`.
- **Genome build declaration** — GRCh37 or GRCh38. The default GTEx v8 MASHR weights are GRCh38; the LD reference panel must match.

**Optional:**

- **Trait classification** — `disease|quantitative`, `risk|protective` direction. Required if you want therapeutic direction interpretation.
- **Tissue selection** — explicit list (`selected_tissues.txt`, one tissue per line) or an LDSC heritability table from a prior step.
- **eQTL summary statistics** — for colocalisation (GTEx v8 lite or full).
- **Per-trait MR design** — instruments restricted to cis-eQTLs of the gene under test, with a covariance / LD matrix.

## Outputs

Per tier, the outputs accumulate into a single Excel workbook and a CSV/PNG portfolio.

| Tier | File | Contents |
|---|---|---|
| 1 | `<tissue>_twas.csv` | Gene-level TWAS results (Z, P, model R², LDR²) |
| 1 | `manhattan_<tissue>.png/svg`, `qq_<tissue>.png/svg` | Standard diagnostics |
| 2 | `coloc_<tissue>.txt` | COLOC PP.H0–PP.H4 per gene |
| 2 | `high_confidence_genes.csv` | PP.H4 > 0.8 subset |
| 3 | `mr_results.csv` | Per-gene cis-MR with IVW / MR-Egger / WM / WMode |
| 3 | `mr_summary.xlsx` | Per-gene sensitivity (Q, intercept, Steiger) |
| 4 | `druggability_scores.csv` | OpenTargets-style protein-class score |
| 4 | `<TRAIT>_Target_Report.xlsx` | Executive summary, evidence layers, ranked targets |
| All | `therapeutic_recommendations.csv` | Inhibit/Activate per gene with confidence |
| All | `multilayer_consistency.csv` | eQTL + TWAS + cis-MR direction agreement |

`<TRAIT>_Target_Report.xlsx` is the headline deliverable: one tab per evidence layer plus an executive summary.

## Clarification Questions

⚠️ **CRITICAL: ASK THIS FIRST**

**Q1. Where are the GWAS summary statistics, and what columns do they have?**
Open the file and confirm `SNP, CHR, BP, A1, A2, BETA/OR, SE, P, N` are present. Without `N` per SNP the LDSC intercept QC is approximate; without `MAF` cis-MR sensitivity is degraded. If the columns have different names, run `validate_gwas_sumstats.py` first to rename them.

Then:

**Q2.** What genome build (`GRCh37` or `GRCh38`)? GTEx v8 MASHR is GRCh38; FUSION's canonical LDREF is GRCh37. Lifting over is straightforward but must happen before tissue selection.

**Q3.** What is the trait — disease (binary, log-OR) or quantitative? What is the **direction** (higher = risk, higher = protective, neutral)? Therapeutic direction depends on this answer.

**Q4.** Which tissues? Options: (a) data-driven LDSC heritability enrichment (run the heritability skill first), (b) biology-driven from the trait-tissue table in `references/tissue_reference_guide.md`, (c) discovery mode (all 54 GTEx tissues with S-MultiXcan).

**Q5.** Compute budget? Local workstation (< 16 GB) → S-PrediXcan only. Server (32+ GB) → FUSION or both. Add ~30 min per tissue for S-PrediXcan, 1–4 h per tissue for FUSION.

**Q6.** Target tier — basic TWAS (Tier 1), TWAS+COLOC (Tier 2, recommended baseline), or full target report (Tier 4)? Tiers chain in order; the higher tier always re-uses lower-tier outputs.

## Standard Workflow

The workflow is a six-phase chain. Outputs of each phase are inputs to the next; do not skip phases.

**Phase 1 — Data preparation.** `validate_gwas_sumstats.py` harmonises column names, removes duplicates and invalid alleles, computes the genomic-control λ, optionally runs the LDSC intercept QC if LDSC is installed. `select_reference_panel.py` picks tissues by LDSC, biology, or comprehensive mode.

**Phase 2 — TWAS association testing.** `run_spredixxcan.py` for the fast track; `run_fusion.py` for the comprehensive track; both write a per-tissue CSV in a common schema (`GENE, TISSUE, ZSCORE, PVALUE, ...`). `plot_twas_results.py` produces Manhattan, QQ, and per-locus plots.

**Phase 3 — Statistical refinement.** `colocalization_analysis.py` runs COLOC per significant TWAS gene with a default ±500 kb window and PP.H4 > 0.8 cutoff. `run_smultixcan.py` runs the cross-tissue meta-analysis for orthogonal corroboration.

**Phase 4 — Therapeutic directionality.** `interpret_therapeutic_direction.py` classifies each high-confidence gene as INHIBIT or ACTIVATE based on the TWAS Z-score sign and trait direction. `multilayer_direction_analysis.py` cross-checks the TWAS direction against the eQTL direction at the lead colocalised SNP and the cis-MR direction.

**Phase 5 — Causal validation.** `mendelian_randomization.py` runs cis-MR per gene using eQTLs as instruments. Sensitivity output mirrors the standalone MR skill (Q, Egger intercept, Steiger).

**Phase 6 — Druggability and reporting.** `druggability_scoring.py` annotates each surviving gene with protein class, known drugs, clinical precedent. `export_results.py` assembles the Excel workbook and the master CSVs.

`integrate_variant_annotation.py` is a side helper that takes the GWAS variants underlying each gene and forwards them to [genetic-variant-annotation](../genetic-variant-annotation/) for SNP-level functional context; it is optional but useful for write-up.

## When Scripts Fail

1. **Fix and retry (~90%)** — missing Python package, S-PrediXcan/FUSION CLI not on PATH, eQTL file naming mismatch. Install / rename / re-run.
2. **Modify the script (~5%)** — to use a different LD reference, edit `ref_ld_chr` arguments in `run_fusion.py`; document the change.
3. **Use as a reference (~4%)** — for an unusual eQTL source (eQTL Catalogue tabix files instead of GTEx), read `colocalization_analysis.py` to learn the IO pattern, then write a thin adapter.
4. **Write from scratch (~1%)** — only when an entire phase needs a different toolchain (e.g. swapping FUSION for SBayesR-derived weights).

## Decision Points

| Decision | Default | Override when |
|---|---|---|
| TWAS tool | S-PrediXcan (fast, MASHR weights) | Multi-model robustness desired: switch to FUSION (top1, enet, lasso, bslmm) |
| Significance threshold | Bonferroni 0.05 / #genes per tissue | Low-power trait: FDR < 0.05 with explicit declaration |
| Tissue strategy | Biology-driven via `tissue_reference_guide.md` | Run LDSC partitioned heritability first when you have time and budget |
| Colocalisation window | ±500 kb of gene boundary | Long-range LD or large gene: extend to ±1 Mb |
| PP.H4 threshold | 0.8 | Pre-clinical screen: 0.5; clinical-grade evidence: 0.9 |
| MR instrument source | cis-eQTLs (gene-anchored) | Trans-MR for systemic exposures only — flag clearly |
| Druggability source | OpenTargets `proteinclass` + DGIdb | Custom internal database: replace `druggability_scoring.py` lookup |

## Common Issues

| Issue | Cause | Solution |
|---|---|---|
| Genomic inflation λGC > 1.1 | Polygenicity or population stratification | Run LDSC intercept (target intercept ≤ 1.05, ratio < 0.15); flag in report if poor |
| No significant TWAS genes | Under-powered GWAS, wrong tissue, missing weights for chromosomes | Try FDR; cross-check tissue choice with `tissue_reference_guide.md`; confirm GWAS has GWS hits in expected loci |
| PP.H4 < 0.5 for most TWAS hits | LD artefacts — affects ~50% of TWAS hits | Expected; filter strictly to PP.H4 > 0.8 |
| Allele mismatch errors at MetaXcan step | Strand flips or A/T, C/G ambiguous SNPs not harmonised | Re-run `validate_gwas_sumstats.py` with `--remove-ambiguous` |
| FUSION out-of-memory on large chromosomes | Per-chromosome RAM peaks ~32 GB | Switch to S-PrediXcan or run chromosome-by-chromosome with `--chr` |
| `S-PrediXcan` returns empty results | Weight database build mismatched the GWAS build | Lift the GWAS, or download a build-matched weight set |
| eQTL file not found per gene | Path convention differs from `--eqtl-dir/<tissue>/<gene>.eqtl.txt` | Adjust `colocalization_analysis.py` glob; or supply a single combined tabix file |
| Therapeutic direction unclear | Trait direction not declared | Pass `--trait-direction risk|protective|quantitative` to `interpret_therapeutic_direction.py` |
| MR fails — too few cis instruments | Gene has only 1 cis eQTL or no LD-independent ones | Skip MR for that gene; rely on TWAS+COLOC alone and flag tier as ≤ 3 |
| Excel report misses a tab | An upstream phase produced no rows | Check the per-phase log; the Excel writer skips empty tables |
| Druggability score is N/A | Gene not in OpenTargets snapshot | Manually annotate with the script's `--manual-class` fallback |
| Plots show no peaks at known loci | GWAS not harmonised properly or columns swapped | Re-validate; confirm `A1` is the effect allele |

## Best Practices

- **Validate before anything else.** A single column-naming mistake at QC time cascades through all six phases.
- **Lift over once, early.** Mixing builds between GWAS, weights, eQTLs, and LD reference is the single most common cause of wrong-looking results.
- **Default to S-PrediXcan + COLOC** for the recommended Tier 2 baseline; FUSION is worth the extra compute only when you need multi-model agreement.
- **Always report PP.H4 alongside TWAS p-values.** A genome-wide-significant TWAS p without colocalisation is a press-release waiting to be retracted.
- **Cis-MR > trans-MR for drug-target hypotheses.** Trans-MR mixes multiple causal pathways; cis-MR isolates the on-target effect.
- **Inhibit/activate calls require a stated trait direction.** Risk vs protective is asymmetric; a positive Z-score means different things for "BMI" and "HDL".
- **Validate against TWAS Hub** (`validate_with_twas_hub.py`) before publication — well-known traits have reference TWAS results.
- **Final ranking** should combine TWAS p, PP.H4, MR p, multi-layer consistency, and druggability into a single composite (`export_results.py` does this with documented weights).

## Suggested Next Steps

- **Variant-level annotation** of the top loci → [genetic-variant-annotation](../genetic-variant-annotation/) to add ClinVar, CADD, regulatory annotation, and protein-coding consequence.
- **Drug-target hypothesis triangulation** → [genetic-target-hypothesis](../genetic-target-hypothesis/) to bring in expression, pathway, and prior-art layers around each ranked target.
- **Trait-trait causal inference** → [mendelian-randomization-twosamplemr](../mendelian-randomization-twosamplemr/) to verify causality between the focal trait and a hypothesised mediator (e.g. LDL → CAD).
- **Risk stratification** → [polygenic-risk-score-prs-catalog](../polygenic-risk-score-prs-catalog/) to apply the GWAS-derived PRS to a target cohort.
- **Pathway analysis** on the surviving gene list using a downstream functional enrichment skill.

## Related Skills

- [mendelian-randomization-twosamplemr](../mendelian-randomization-twosamplemr/) — Stand-alone causal inference between two traits.
- [polygenic-risk-score-prs-catalog](../polygenic-risk-score-prs-catalog/) — Individual-level prediction.
- [genetic-variant-annotation](../genetic-variant-annotation/) — Functional annotation of the variants underlying TWAS hits.
- [genetic-target-hypothesis](../genetic-target-hypothesis/) — Multi-evidence target prioritisation.

## References

### Files in `references/`

- `installation-guide.md` — End-to-end install (FUSION, GTEx weights, LD panels, eQTL Catalogue).
- `ldsc_qc_guidelines.md` — LDSC intercept interpretation, lambda thresholds.
- `tissue_reference_guide.md` — Trait → tissue mapping (cardiovascular, metabolic, immune, neurological, cancer, etc.).
- `fusion_best_practices.md` — Per-model FUSION configuration, when each prediction model wins.
- `spredixxcan_best_practices.md` — S-PrediXcan / S-MultiXcan parameter advice.
- `therapeutic_interpretation_guide.md` — Inhibit/activate logic, multi-layer consistency framework.
- `twas_hub_validation_guide.md` — Comparing your results against published TWAS at <http://twas-hub.org/>.
- `troubleshooting_guide.md` — Common errors and resolutions, beyond the table above.

### Primary citations

- Gusev A, et al. (2016). Integrative approaches for large-scale transcriptome-wide association studies — FUSION. *Nat Genet* 48:245–252. [doi:10.1038/ng.3506](https://doi.org/10.1038/ng.3506)
- Barbeira AN, et al. (2018). Exploring the phenotypic consequences of tissue specific gene expression variation inferred from GWAS summary statistics — S-PrediXcan. *Nat Commun* 9:1825. [doi:10.1038/s41467-018-03621-1](https://doi.org/10.1038/s41467-018-03621-1)
- Barbeira AN, et al. (2019). Integrating predicted transcriptome from multiple tissues improves association detection — S-MultiXcan. *PLoS Genet* 15:e1007889. [doi:10.1371/journal.pgen.1007889](https://doi.org/10.1371/journal.pgen.1007889)
- Giambartolomei C, et al. (2014). Bayesian test for colocalisation between pairs of genetic association studies using summary statistics — COLOC. *PLoS Genet* 10:e1004383. [doi:10.1371/journal.pgen.1004383](https://doi.org/10.1371/journal.pgen.1004383)
- Hemani G, et al. (2018). The MR-Base platform supports systematic causal inference. *eLife* 7:e34408. [doi:10.7554/eLife.34408](https://doi.org/10.7554/eLife.34408)
- Bulik-Sullivan B, et al. (2015). LD Score regression distinguishes confounding from polygenicity in GWAS. *Nat Genet* 47:291–295. [doi:10.1038/ng.3211](https://doi.org/10.1038/ng.3211)

### Online resources

- FUSION: <http://gusevlab.org/projects/fusion/>
- MetaXcan / S-PrediXcan / S-MultiXcan: <https://github.com/hakyimlab/MetaXcan>
- PredictDB (GTEx v8 weights): <https://predictdb.org/>
- GTEx Portal: <https://gtexportal.org/>
- TWAS Hub: <http://twas-hub.org/>
- MR-Base: <https://www.mrbase.org/>
- eQTL Catalogue: <https://www.ebi.ac.uk/eqtl/>
