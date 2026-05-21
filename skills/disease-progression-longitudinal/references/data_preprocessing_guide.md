# Data Preprocessing Guide

`load_and_preprocess_data()` in `scripts/load_and_preprocess.py` is the single entry point — it forwards to the data-type-specific branches below. This note documents what each branch does and what to set.

## Common requirements

- Feature matrix: rows are features, columns are samples. CSV/TSV with a header row. Sample IDs in the column header must match `sample_id` values in the metadata.
- Metadata: a CSV/TSV with at least `sample_id`, `patient_id`, `timepoint` (numeric).
- Optional metadata columns: `batch`, `treatment`, `outcome`, plus any clinical covariates.

The loader checks:

- `≥ min_patients` distinct `patient_id` (default 10)
- `≥ min_timepoints` per patient (default 3)
- All sample IDs present in both files
- No duplicate `(patient_id, timepoint)` pairs

## RNA-seq (`data_type='rnaseq'`)

Default normalization: `log_cpm` (log2(CPM + 1)).

Steps:

1. Drop genes with all-zero counts.
2. Compute counts-per-million (CPM) per sample.
3. Apply `log2(CPM + 1)`.
4. Optional: ComBat batch correction via `sva` (R) — set `batch_correction=True` and provide `batch_column='batch'`.
5. Filter genes by variance threshold (default 0.1).
6. Cap to `max_features` most-variable genes (default 10 000).

If your input is already a normalized expression matrix (e.g., TPM/RMA/microarray), use `normalization='log2'` to apply only the log step.

## Proteomics (`data_type='proteomics'`)

Default normalization: `log2`.

Steps:

1. `log2(intensity + 1)` — handles LFQ intensities and TMT ratios consistently.
2. Optional median centering per sample (handled inside the function for proteomics input).
3. ComBat if `batch_correction=True`.
4. Variance filter.

Note: TimeAx in `ratio` mode requires non-negative values. Do not Z-score before TimeAx; if you've already Z-scored externally, switch to `method='lmm'` or run with `ratio=FALSE` in the TimeAx R call.

## Metabolomics (`data_type='metabolomics'`)

Default normalization: `quantile` (with a log step beforehand).

Steps:

1. Replace zeros with `min(non-zero) / 2`.
2. `log2`.
3. Quantile normalization across samples (forces matching distributions).
4. Variance filter.

Quantile normalization is more aggressive than median centering — it will erase a real biology-wide directional change if every metabolite shifts in the same direction. Inspect the post-normalization distributions before proceeding.

## Clinical biomarkers (`data_type='clinical'`)

Default normalization: `zscore` (per-feature standardization).

Steps:

1. Drop rows with all-missing values.
2. `(x - μ_feature) / σ_feature` across samples.
3. No batch correction by default (typically not needed).

Clinical biomarkers usually arrive on incommensurable scales (mg/dL vs. count vs. score), so a per-feature Z-score is what you want. **Don't use this output with TimeAx in `ratio` mode** — choose LMM or HMM, or run TimeAx with `ratio=FALSE`.

## Batch correction

Set `batch_correction=True` and `batch_column='batch'` to call `sva::ComBat` via the R wrapper. Diagnostic check after correction:

1. PCA: samples should no longer separate primarily by batch.
2. Within-patient variance should drop slightly.
3. Between-batch differences in mean expression should shrink toward zero.

If batch correction hurts within-patient signal (drops monotonicity below 0.3), drop it and add batch as a fixed effect in downstream LMMs instead.

## Variance filtering

`filter_low_variance=True` drops features whose variance falls below `variance_threshold` (default 0.1, on the normalized scale). This is a coarse de-noising step — it tends to remove technical zeros and constant features without affecting biology.

`max_features` is a hard cap that keeps the most-variable subset. Default 10 000; lower to 5 000 if you run into memory limits in TimeAx.

## Missing value handling

The preprocessor handles missing values via three strategies (`handle_missing` argument):

- `drop` (default) — remove features with any missingness.
- `impute` — k-NN imputation across samples within feature.
- `none` — pass through unchanged.

For TMT proteomics with structured missingness, prefer `impute` (or impute upstream with `proteomics-diff-exp`'s MinProb approach). For RNA-seq counts, `drop` is fine — counts of zero are not missing values.
