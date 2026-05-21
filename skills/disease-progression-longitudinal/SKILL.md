---
id: "skill_2ae9b55b1fee4603b04b008ff21603de"
name: "disease-progression-longitudinal"
display-name: "Disease Progression Trajectory Analysis"
short-description: "Reconstruct consensus disease trajectories from longitudinal patient omics data, assign pseudotime, identify trajectory-associated features, and validate against clinical outcomes. Use when you have ≥10 patients with ≥3 timepoints each."
category: "clinical"
keywords: "disease progression, pseudotime, longitudinal, trajectory alignment, TimeAx, linear mixed models, hidden Markov model, polynomial regression"
version: "1.0"
last-updated: "2026-05-20"
---

# Disease Progression Trajectory Analysis

Order longitudinal patient samples along a consensus disease pseudotime, find the features that drive that ordering, and check the result against clinical outcomes. Default backend is TimeAx multiple trajectory alignment (Frishberg et al., *Nat. Commun.* 2023); linear mixed models and HMMs are available as alternatives when sampling is regular or stages are discrete.

## When to Use This Skill

Use this skill when you need to:

- ✅ Reconstruct disease progression from time-series patient data
- ✅ Assign pseudotime to samples with irregular sampling intervals
- ✅ Identify features (genes, proteins, metabolites) that change along the trajectory
- ✅ Stratify patients into fast vs. slow progressors
- ✅ Predict clinical outcomes from pseudotime position
- ✅ Validate a computational staging against an existing clinical score

Don't use this skill for:

- ❌ Single-cell trajectory inference (use `scrna-trajectory-inference`)
- ❌ Cross-sectional cohorts without repeated measures (use `bulk-omics-clustering`)
- ❌ Survival analysis on single-timepoint data → `survival-analysis-clinical`
- ❌ Branching developmental trajectories — TimeAx assumes a linear consensus

**Hard data requirements.** ≥10 patients (20+ recommended), ≥3 timepoints per patient, numeric timepoints in any unit (days/months/years). Works with cross-sectional + longitudinal mixed cohorts. All values must be positive when using TimeAx in `ratio` mode (do not Z-score before TimeAx; it disables the ratio mechanism).

## Quick Start

The pipeline is fully Python-driven; TimeAx calls out to R only for the trajectory alignment step.

```python
from scripts.load_and_preprocess import load_example_data, load_and_preprocess_data
from scripts.run_trajectory_analysis import run_trajectory_analysis
from scripts.generate_all_plots import generate_all_plots
from scripts.export_results import export_all

# Demo: GSE128959 bladder cancer recurrence (TimeAx paper)
data, metadata = load_example_data('gse128959')
data.to_csv('gse128959_expression.csv')
metadata.to_csv('gse128959_metadata.csv', index=False)

data, metadata, prep_stats = load_and_preprocess_data(
    'gse128959_expression.csv', 'gse128959_metadata.csv',
    data_type='rnaseq', min_patients=10, min_timepoints=3,
)
results = run_trajectory_analysis(data, metadata, method='timeax')
generate_all_plots(data, metadata, results, output_dir='trajectory_results')
export_all(data=data, metadata=metadata, results=results,
           output_dir='trajectory_results')
```

If TimeAx isn't installed, the workflow falls back to a synthetic dataset (15 patients × 5 timepoints) and a mock backend so you can still walk the pipeline end-to-end.

## Installation

**R** for TimeAx alignment:

```r
install.packages("remotes")
remotes::install_github("amitfrish/TimeAx")
install.packages(c("ggplot2", "ggprism"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("sva")          # ComBat batch correction for demo loader
```

**Python ≥ 3.9** for the orchestration, preprocessing, and plotting:

```bash
pip install numpy pandas scipy scikit-learn statsmodels lifelines \
            seaborn matplotlib umap-learn reportlab
pip install hmmlearn                # optional: HMM alternative backend
```

| Package | Version | License | Commercial use |
|---------|---------|---------|----------------|
| TimeAx | ≥0.1.0 | MIT | yes |
| NumPy | ≥1.21 | BSD | yes |
| pandas | ≥1.3 | BSD | yes |
| SciPy | ≥1.7 | BSD | yes |
| scikit-learn | ≥1.0 | BSD | yes |
| statsmodels | ≥0.13 | BSD | yes |
| lifelines | ≥0.27 | MIT | yes |
| seaborn | ≥0.11 | BSD | yes |
| matplotlib | ≥3.5 | PSF | yes |
| umap-learn | ≥0.5 | BSD | yes |
| reportlab | ≥3.6 | BSD | yes |
| hmmlearn | ≥0.3 | BSD | yes |
| ggprism (R) | ≥1.0.3 | GPL (≥3) | yes |
| sva (R) | ≥3.40 | Artistic-2.0 | yes |

## Inputs

**Required.**

- Data matrix (features × samples) as CSV/TSV. Rows = genes/proteins/metabolites/clinical biomarkers; columns = sample IDs.
- Sample metadata with columns `sample_id`, `patient_id`, `timepoint` (numeric).

**Optional.**

- `outcome`, `treatment`, `batch`, or any other clinical covariates as columns in metadata — they are picked up by the clinical-validation helpers and the trajectory plots.

## Outputs

**CSV tables.**

- `pseudotime_assignments.csv` — per-sample pseudotime.
- `trajectory_features.csv` — features passing FDR with their polynomial degree, R², direction, and q-value.
- `all_feature_statistics.csv` — every feature tested, ranked by p.
- `patient_summaries.csv` — per-patient progression rate, number of timepoints, pseudotime range.

**Analysis objects.**

- `timeax_model.pkl` — TimeAx model state; reload with `pickle.load(open("timeax_model.pkl", "rb"))`.
- `model_metadata.json` — parameters, quality metrics (monotonicity, robustness, EPV).

**Reports.**

- `analysis_report.pdf` (when `reportlab` is installed) and `SUMMARY.txt`.

**Plots (PNG + SVG at 300 DPI).**

R-side (from `run_timeax.R`):

- `timeax_pseudotime_vs_time` — per-patient pseudotime vs. real time
- `timeax_progression_rates` — fast vs. slow progressors
- `timeax_seed_dynamics` — seed features along pseudotime
- `timeax_uncertainty` — per-sample pseudotime uncertainty

Python-side (from `generate_all_plots.py`):

- `patient_trajectories_pca`, `patient_trajectories_umap`
- `trajectory_heatmap`, `trajectory_trends`
- `pseudotime_vs_stage`, `patient_progression`
- `seed_feature_heatmap`

## Clarification Questions

⚠️ **CRITICAL: ASK THIS FIRST.**

1. **Input data.** Do you have a longitudinal data matrix and sample metadata to upload (with `sample_id`, `patient_id`, `timepoint`)? If not, the GSE128959 bladder cancer demo (18 patients, 84 samples, ~17 K genes, TimeAx paper) runs in about a minute. **If the user picks the demo, skip questions 2–6.**

2. **Data type.** RNA-seq, proteomics, metabolomics, clinical biomarkers, or multi-omics? Drives the preprocessing branch (`log_cpm` vs. `log2` vs. `quantile`).

3. **Study design.** Number of patients (min 10), timepoints per patient (min 3), sampling pattern (regular or irregular), time units and range.

4. **Disease context.** Disease type, treatment status, available clinical outcomes (survival, relapse, response), known staging.

5. **Goal.** Pseudotime ordering, patient stratification, biomarker discovery, outcome prediction, or trajectory comparison across cohorts?

6. **Backend.** TimeAx (default, handles irregular sampling), linear mixed models (regular sampling), HMM (discrete stages), or unsure?

## Standard Workflow

Four scripts. Each prints a verification line on success.

**Step 1 — load & preprocess.**

```python
from scripts.load_and_preprocess import load_and_preprocess_data
data, metadata, prep_stats = load_and_preprocess_data(
    data_file='patient_expression.csv',
    metadata_file='sample_metadata.csv',
    data_type='rnaseq',           # 'rnaseq' | 'proteomics' | 'metabolomics' | 'clinical'
    min_patients=10,
    min_timepoints=3,
)
```

Look for: `okay Data loaded and preprocessed successfully!`

**Step 2 — run trajectory analysis.**

```python
from scripts.run_trajectory_analysis import run_trajectory_analysis
results = run_trajectory_analysis(
    data, metadata,
    method='timeax',              # 'timeax' | 'lmm' | 'hmm'
    patient_column='patient_id',
    time_column='timepoint',
)
```

Look for: `okay Trajectory analysis completed successfully!`

`results` is a dict with `pseudotime`, `trajectory_features`, `model`, `robustness_score`, `monotonicity_score`, `method`, `feature_stats`, `r_plot_files`, and `seed_features`.

**Step 3 — plots.**

```python
from scripts.generate_all_plots import generate_all_plots
generate_all_plots(data, metadata, results, output_dir='trajectory_results')
```

Look for: `okay All visualizations generated successfully!`

**Step 4 — exports.**

```python
from scripts.export_results import export_all
export_all(data=data, metadata=metadata, results=results,
           output_dir='trajectory_results')
```

Look for: `=== Export Complete ===`

## When Scripts Fail

1. **Fix and retry** — install the missing package and re-run.
2. **Modify the script** — adjust preprocessing thresholds, polynomial degree, or alignment parameters in place.
3. **Reference and adapt** — copy a helper for a one-off variant.
4. **Write from scratch** — last resort; document why.

## Decision Points

- **TimeAx vs. LMM vs. HMM.** TimeAx for irregular sampling and a continuous trajectory (default). LMM when each patient has the same timepoints and you want fixed-effect coefficients. HMM when you believe in discrete latent stages.
- **Z-score before TimeAx?** No. TimeAx in `ratio` mode requires positive values; Z-scoring destroys that.
- **Feature filtering.** Cap at 5–10 K most-variable features before TimeAx if memory is tight.
- **FDR threshold.** Default `q < 0.05` (Benjamini–Hochberg). If no genome-wide hits survive, the workflow re-tests the TimeAx seed features (lighter FDR burden), then falls back to nominal `p < 0.05` on seeds.
- **Quality metric.** Prefer within-patient pseudotime monotonicity over `robustness()` — the v0.1.1 robustness implementation can return misleading negative values.

## Common Issues

| Symptom | Likely cause | Resolution |
|---------|--------------|------------|
| Negative robustness score | Known TimeAx v0.1.1 bug | Use the within-patient monotonicity metric instead (`results['monotonicity_score']`) |
| 0 trajectory features at FDR < 0.05 | Stringent FDR on genome-wide test | Workflow auto-falls back to seed-only testing, then to nominal p < 0.05 on seeds |
| `MemoryError` during alignment | >20 K features | Pre-filter to 5–10 K most variable; `max_features` does this in `load_and_preprocess_data()` |
| SVG export warning | `cairo` system library missing | Ignore — PNG always succeeds |
| Batch effects dominate PCA | Uncorrected batch | Pass `batch_correction=True` and `batch_column="batch"` to preprocessing |
| `R TimeAx not available` | R or TimeAx package missing | `Rscript -e 'remotes::install_github("amitfrish/TimeAx")'` |
| `Ratio mode disabled` warning | Negative values in input | Use log2/log-CPM/TPM, not Z-scores |
| PDF report skipped | `reportlab` not installed | `pip install reportlab`; `SUMMARY.txt` still generated |
| Per-patient pseudotime non-monotonic | Real biology or short range | Inspect `patient_trajectories_pca.png`; check time range > 2 timepoints in days |
| `KeyError: patient_id` | Metadata column name mismatch | Pass `patient_column=...` / `time_column=...` to `run_trajectory_analysis` |
| Mock backend triggered | TimeAx import failed | Install R + TimeAx; mock is for plumbing tests only |

## Best Practices

- Always cite TimeAx's `seed_features` in the methods text — they define the alignment.
- Validate computational pseudotime against an existing clinical score (stage, biomarker) using `clinical_validation.py` before claiming biological discovery.
- Persist the model and metadata JSON so new samples can be projected later with `timeax_alignment.project_new_samples()`.
- Quote `q` for FDR-adjusted p-values, `p` for raw values consistently in the report.

## Suggested Next Steps

1. **Functional enrichment** of trajectory features → `functional-enrichment-from-degs` / `pathway-enrichment`.
2. **Transcription factor activity** along pseudotime → `upstream-regulator-analysis`.
3. **Gene regulatory network** dynamics → `grn-pyscenic`.
4. **Survival association** of pseudotime tertiles → `survival-analysis-clinical`.
5. **Project new samples** onto the trained trajectory → `timeax_alignment.project_new_samples()`.

## Related Skills

**Upstream — data sources.**

- `bulk-rnaseq-counts-to-de-deseq2`
- `proteomics-diff-exp`

**Downstream — interpretation.**

- `pathway-enrichment` — enrichment of trajectory features
- `upstream-regulator-analysis` — TF drivers
- `grn-pyscenic` — regulatory networks

**Alternative methods.**

- `scrna-trajectory-inference` — single-cell branching trajectories
- `survival-analysis-clinical` — single-timepoint outcome analysis

## References

- Frishberg A, van den Munckhof ICL, Ter Horst R, et al. *Reconstructing disease dynamics for mechanistic insights and clinical benefit*. Nat. Commun. 2023;14:6940.
- Bates D, Mächler M, Bolker B, Walker S. *Fitting Linear Mixed-Effects Models Using lme4*. J. Stat. Softw. 2015;67(1):1–48.
- Schmidt AF, Heerspink HJL, Denig P, et al. *Disease trajectory browser for exploring temporal, population-wide disease progression patterns*. Nat. Commun. 2020;11:4952.
- TimeAx GitHub: <https://github.com/amitfrish/TimeAx>
- Local references:
  - [`references/timeax_methodology.md`](references/timeax_methodology.md) — algorithm walk-through
  - [`references/lmm_hmm_alternatives.md`](references/lmm_hmm_alternatives.md) — when to switch backends
  - [`references/method_comparison.md`](references/method_comparison.md) — head-to-head trade-offs
  - [`references/data_preprocessing_guide.md`](references/data_preprocessing_guide.md) — per-omics preprocessing
  - [`references/validation_framework.md`](references/validation_framework.md) — quality metrics and clinical validation
  - [`references/troubleshooting_guide.md`](references/troubleshooting_guide.md) — debug recipes
  - [`references/workflow_integration.md`](references/workflow_integration.md) — feeding pseudotime into downstream skills
