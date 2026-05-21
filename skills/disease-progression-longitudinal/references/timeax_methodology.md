# TimeAx Methodology

TimeAx (Frishberg et al., *Nat. Commun.* 2023) reconstructs a consensus disease trajectory by aligning multiple patient trajectories that may have been sampled at different timepoints. This note walks through what the algorithm does and which knobs matter.

## High-level algorithm

1. **Seed selection.** Pick a small subset (default 50) of features that move coherently within patients across time. These act as anchors for the alignment.
2. **Iterative trajectory alignment.** For each of `n_iterations` rounds (default 100), warp every patient's sample series onto a shared time axis using dynamic time warping on the seed features. Average across iterations to suppress patient-specific noise.
3. **Consensus trajectory.** Fit a smooth curve through the aligned samples. This curve defines the pseudotime axis.
4. **Pseudotime assignment.** Project every sample onto the consensus to get a scalar pseudotime in [0, 1].
5. **Robustness assessment.** Optionally leave-one-out re-run the alignment and compute the agreement of pseudotimes across LOO models.

## Inputs

- Feature matrix on a positive scale (log-CPM, RMA, TPM — not Z-scored).
- Sample metadata with `patient_id` and a numeric `timepoint`.
- TimeAx works best when:
  - 10+ patients with 3+ timepoints each
  - The data is approximately monotonic on average within patients (`monotonicity > 0.5` is good, 0.3–0.5 moderate)
  - The time range spans roughly half a clinical course

## Outputs from `run_timeax_alignment`

The wrapper returns `(model, results)` where `results` is a dict:

| Key | Type | Meaning |
|-----|------|---------|
| `pseudotime` | ndarray (n_samples,) | Per-sample pseudotime in [0, 1] |
| `robustness` | float | LOO robustness score (treat as advisory — see caveat below) |
| `monotonicity` | float or None | Spearman rank between pseudotime and real time, within-patient averaged |
| `seed_features` | list[str] | Feature IDs used as alignment anchors |
| `r_plot_files` | list[str] | R-generated diagnostic plot paths |

## Choice of `n_iterations` and `n_seeds`

- `n_iterations = 100` is the paper default. Halving it usually changes pseudotime by <0.02 per sample.
- `n_seeds = 50` is robust for cohorts of ~20 patients. Raise to 100 for noisier omics, drop to 25 for fast diagnostics.
- Both knobs trade compute against stability. Time scales roughly linearly with `n_iterations`.

## Caveat: the `robustness()` metric

In TimeAx v0.1.1, `robustness()` can return values below zero on perfectly valid data. The pipeline reports it for completeness but treats within-patient monotonicity as the primary quality signal. If you have to publish a single number, report monotonicity with the threshold (`> 0.5` good, 0.3–0.5 moderate, below 0.3 weak).

## What the seed features mean

The seeds are the features TimeAx leaned on to align trajectories. They are usually the most biologically interpretable result of the run — they are by construction monotonically changing in concert across patients. Inspect them with the `timeax_seed_dynamics` plot and `interpret_seed_features()` in `timeax_alignment.py`.

Re-running with a different `random_state` will pick a slightly different seed set; if the alignment is real, the resulting pseudotimes still correlate strongly (Spearman ρ > 0.9).

## Projecting new samples

After fitting, you can stage new patients on the trained trajectory:

```python
from scripts.timeax_alignment import project_new_samples
new_pseudotime = project_new_samples(model, new_data_matrix)
```

The projection is deterministic given the model — it does not refit.

## Limits of the method

- Assumes a single monotonic axis. Branching disease courses (e.g., responders vs. non-responders following different paths) will be collapsed into one trajectory; check the per-patient pseudotime plot for evidence of bifurcation.
- Sensitive to large blocks of all-zero samples; TimeAx will spuriously align them at the same pseudotime. Drop zero-variance samples in preprocessing.
- Does not natively model treatment timing — encode treatment as a covariate in downstream Cox or LMM analyses.
- The pseudotime is identifiable only up to direction. The pipeline orients it so higher pseudotime corresponds to later observed time on average; verify this on your `timeax_pseudotime_vs_time` plot.
