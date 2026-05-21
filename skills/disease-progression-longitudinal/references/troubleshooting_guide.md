# Troubleshooting Guide

Recipes for the failure modes that come up in practice.

## TimeAx-side problems

### "R not available" / `Rscript: command not found`

The Python wrapper shells out to R for the alignment step. Install R 4.0+ and the TimeAx package:

```bash
# macOS
brew install r
# Ubuntu
sudo apt-get install r-base
# Then in R
Rscript -e 'install.packages("remotes"); remotes::install_github("amitfrish/TimeAx")'
```

If R is permanently unavailable, fall back to `method='lmm'` or `method='hmm'`.

### `Error: ratio mode disabled (negative values present)`

TimeAx defaults to `ratio=TRUE`, which divides feature values within patients and requires non-negative inputs. Check that the matrix wasn't Z-scored upstream. If you must use Z-scored data, edit `scripts/run_timeax.R` and set `ratio=FALSE`.

### `MemoryError` during alignment

Too many features for the available RAM. Set `max_features=5000` in `load_and_preprocess_data()`, or restart the workflow with a coarser variance filter (`variance_threshold=0.5`).

### Negative robustness score

Known v0.1.1 bug. Ignore the number and check `monotonicity_score` instead.

### `seed_features` is empty

The seed picker found no monotonically coherent features. Causes and fixes:

- Cohort too small (< 10 patients) — collect more data.
- Time range too short (< 2 distinct timepoints per patient) — `min_timepoints` doesn't help here; you literally don't have a temporal axis to align.
- All features filtered out by variance — lower `variance_threshold`.

## Python-side problems

### `ModuleNotFoundError: TimeAx`

You're invoking the `mock_timeax.py` placeholder. That's fine for plumbing tests but not for real analysis. Install the R TimeAx package (above) so the workflow uses `timeax_r_wrapper.py`.

### `KeyError: 'patient_id'`

Metadata column name mismatch. Either rename the column, or pass `patient_column='your_col_name'` to `run_trajectory_analysis()`.

### `ValueError: Data and metadata dimensions don't match`

The number of columns in the feature matrix doesn't equal the number of rows in metadata. Likely you have orphan samples in one file. Reconcile with:

```python
common = set(data.columns) & set(metadata['sample_id'])
data = data[list(common)]
metadata = metadata[metadata['sample_id'].isin(common)]
```

### `LinAlgError` during polynomial fit

A feature has constant or near-constant values, blowing up the design matrix. The script catches these and assigns `best_degree=0`. If many features trip this, your variance filter is too lax — raise `variance_threshold`.

### `umap-learn` not installed

UMAP plots are skipped; PCA plots still work. To get UMAP:

```bash
pip install umap-learn
```

## Pipeline-flow problems

### "No trajectory features at FDR < 0.05"

The workflow auto-falls back in this case:

1. Re-tests just the TimeAx seed features (lighter FDR burden).
2. Falls further to nominal `p < 0.05` on seeds if step 1 also fails.

If both fall back, you likely have a real null. Inspect the within-patient monotonicity — if it's < 0.3, the trajectory is too noisy to find features.

### PCA shows samples grouped by batch

Re-run preprocessing with `batch_correction=True` and a `batch` metadata column. If batch correction makes the trajectory worse, leave it off and add batch as a fixed effect in the downstream LMM.

### Per-patient pseudotime is non-monotonic

Look at `patient_trajectories_pca.png` and `patient_progression.png`. Common causes:

- **True biology** (regression, treatment response): real, but it means your trajectory is not a one-way road. Consider running TimeAx separately on responders and non-responders.
- **Batch effect within patient.** Each timepoint was processed on a different day/instrument. Add batch correction.
- **Outlier sample.** One mis-labelled timepoint can pin the patient out of order. Drop it and re-run.

### PDF report missing

`pip install reportlab` and re-export. `SUMMARY.txt` is always generated regardless.

### `pseudotime_vs_stage.png` is blank

Your metadata doesn't have a `stage` column, so the helper has nothing to plot. Add a `stage` column (e.g., from clinical staging) or accept the missing panel.

## Quality checklist before reporting results

- [ ] Within-patient monotonicity > 0.5 (acceptable down to 0.3 with explicit caveat)
- [ ] PCA does **not** cluster primarily by batch
- [ ] Trajectory features pass FDR (or, with a written caveat, nominal p on seeds)
- [ ] Seed features make biological sense (enrichment, literature)
- [ ] Pseudotime correlates with at least one external clinical score
- [ ] Survival or outcome prediction with pseudotime is at least as good as observed timepoint
- [ ] Persisted: `timeax_model.pkl`, `model_metadata.json`, `trajectory_features.csv`
