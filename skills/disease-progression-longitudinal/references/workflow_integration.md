# Workflow Integration

How to feed pseudotime, trajectory features, and the TimeAx model into downstream skills, and how to project new samples.

## Outputs you can hand off

After running `export_all()`, the `output_dir` will contain:

```
trajectory_results/
├── pseudotime_assignments.csv      # sample_id, patient_id, timepoint, pseudotime
├── trajectory_features.csv         # features passing FDR with q, R², direction
├── all_feature_statistics.csv      # every feature tested
├── patient_summaries.csv           # per-patient progression rate
├── timeax_model.pkl                # pickle of the fitted model
├── model_metadata.json             # parameters + quality metrics
├── SUMMARY.txt                     # human-readable summary
├── analysis_report.pdf             # if reportlab available
└── *.png / *.svg                   # all plots
```

The two artefacts that travel best to downstream skills are `pseudotime_assignments.csv` and `trajectory_features.csv`.

## Downstream wiring

### Pathway enrichment

Use the trajectory feature list as the input gene set:

```python
import pandas as pd
features = pd.read_csv("trajectory_results/trajectory_features.csv")
top = features.sort_values("r_squared", ascending=False).head(500)
top["feature"].to_csv("trajectory_top500_genes.txt", index=False, header=False)
```

Feed that gene list into `pathway-enrichment` or `functional-enrichment-from-degs`.

### Transcription factor activity

`upstream-regulator-analysis` accepts pseudotime as a continuous covariate. Compute per-sample TF activities, then regress them on pseudotime to find the TFs that move along the trajectory. The eigengenes in `coexpression-network` work similarly.

### Survival analysis

Use pseudotime as a continuous Cox covariate or split into tertiles:

```python
import pandas as pd
pt = pd.read_csv("trajectory_results/pseudotime_assignments.csv")
clinical = pd.read_csv("clinical.csv")
merged = clinical.merge(pt[["sample_id", "pseudotime"]], on="sample_id")
merged["pt_tertile"] = pd.qcut(merged["pseudotime"], 3,
                                labels=["Low", "Mid", "High"])
merged.to_csv("clinical_with_pseudotime.csv", index=False)
```

Then feed `clinical_with_pseudotime.csv` to `survival-analysis-clinical`, using `pt_tertile` as the stratification variable or `pseudotime` as a Cox covariate.

### Multi-omics integration

`multi-omics-integration` can use pseudotime as the supervised target for cross-omics factors. Pass the pseudotime column alongside the omics matrices; the factor model will preferentially recover axes that explain pseudotime variance.

## Projecting new samples

After fitting, you can stage new patients (or new timepoints from existing patients) onto the trained trajectory without refitting.

```python
import pickle
import pandas as pd
from scripts.timeax_alignment import project_new_samples

with open("trajectory_results/timeax_model.pkl", "rb") as f:
    model = pickle.load(f)

new_data = pd.read_csv("new_patients_expression.csv", index_col=0)
new_pseudotime = project_new_samples(model, new_data)
new_pseudotime.to_csv("new_pseudotime.csv")
```

Caveats:

- The new matrix must use the **same feature IDs and same preprocessing** as the original. Re-run `load_and_preprocess_data` with identical arguments, then drop into projection.
- Pseudotimes for new samples are on the same [0, 1] axis as the original cohort.
- Confidence in the projection drops if the new sample's feature profile is far from the convex hull of the training samples. Inspect with PCA.

## Round-tripping with batch effects

If a new batch has a different mean expression baseline than the training cohort, projection will be biased toward whichever pseudotime end the batch happens to resemble. Two mitigations:

1. Train batch correction on the **combined** cohort (`load_and_preprocess_data(batch_correction=True)`), then re-fit TimeAx.
2. Z-score features within batch before projection — only viable if you're using `ratio=FALSE` in TimeAx.

## Comparing two cohorts

Train on cohort A, project cohort B (independent validation). Then:

- Spearman ρ between projected pseudotime and cohort B's clinical staging — primary validation metric.
- Match feature dynamics: re-run the polynomial regression step on cohort B with cohort A's pseudotime; the overlap of FDR-significant features is the cross-cohort replication rate.

A trajectory that replicates on an independent cohort is publishable; one that doesn't almost certainly captured cohort-specific noise.

## What not to do

- Don't feed Z-scored data into TimeAx in `ratio` mode.
- Don't re-train pseudotime on the union of cohorts, then claim cross-cohort validation — that's data leakage.
- Don't quote `robustness()` as the headline quality metric. Quote within-patient monotonicity.
- Don't ignore informative missingness — if patients with missing follow-up have systematically different pseudotimes, the trajectory is biased.
