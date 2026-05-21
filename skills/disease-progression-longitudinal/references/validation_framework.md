# Validation Framework

Three layers of validation. Run them in order; each catches a different failure mode.

## Layer 1 — internal trajectory quality

These don't compare against external data, just confirm the trajectory is internally consistent.

### Within-patient monotonicity

For each patient with `≥ 3` timepoints, compute Spearman ρ between pseudotime and observed timepoint. Average across patients.

- ρ > 0.5 — strong; trust the pseudotime
- ρ ∈ [0.3, 0.5] — moderate; report with caveats
- ρ < 0.3 — weak; revisit preprocessing or backend choice

`run_trajectory_analysis()` reports this as `results['monotonicity_score']`.

### LOO pseudotime stability (TimeAx-specific)

Hold out one patient at a time, refit the alignment, and project the held-out patient. Correlation of pseudotime between full-cohort and LOO model:

- ρ > 0.9 — robust
- ρ > 0.8 — acceptable
- ρ < 0.8 — overfit; consider more seeds, more iterations, or a different backend

### Robustness score caveat

`robustness()` in TimeAx v0.1.1 can return negative values on valid data. Treat it as a soft check and rely on monotonicity instead.

## Layer 2 — clinical concordance

Now compare pseudotime against external clinical signal. `clinical_validation.py` exposes four helpers:

### `correlate_with_clinical_scores`

Spearman correlation between pseudotime and each numeric clinical score in metadata. Use for continuous biomarkers (PSA, hsCRP, viral load).

- ρ > 0.3 and p < 0.05 — biologically meaningful
- Stronger correlations expected when the score and pseudotime measure similar biology

### `compare_by_clinical_stage`

ANOVA across categorical clinical stages. Pseudotime should increase monotonically across stages. Use Tukey HSD for pairwise comparisons.

### `survival_analysis`

Split patients by pseudotime tertiles, then run a log-rank test on time-to-event outcomes. Outputs HR with 95% CI per tertile vs. the lowest. Pseudotime should stratify survival if it reflects real disease progression.

### `outcome_prediction`

Train a logistic regression / RF classifier with pseudotime as the only predictor and a binary outcome (responder/non-responder, alive/dead at year 1). Report AUC. Useful as a head-to-head against an existing clinical score:

- AUC of pseudotime > AUC of existing score → potential clinical utility
- AUC of pseudotime ≪ AUC of existing score → trajectory is not capturing what matters for outcome

## Layer 3 — feature-level biological plausibility

Check that the seed features and top trajectory features make biological sense.

### Seed feature interpretation

`interpret_seed_features()` in `timeax_alignment.py` cross-references TimeAx seeds against curated gene-disease databases. Useful sanity check — seeds for a known disease should hit a recognizable pathway.

### Enrichment of trajectory features

Feed `trajectory_features.csv` into `pathway-enrichment` or `functional-enrichment-from-degs`. Coherent enrichment (immune pathways for inflammatory disease, neuronal pathways for neurodegeneration) is a strong positive signal; scattered enrichment suggests noise.

### Polynomial degree distribution

In `trajectory_features.csv`, check the distribution of `best_degree`:

- Most features at degree 1 — disease progression is mostly monotonic. Expected for many cancers.
- Many features at degrees 2–3 — non-monotonic dynamics (peak-then-decline). Common for inflammatory or immune kinetics.
- All features at degree 0 — alignment likely failed; pseudotime is uninformative.

## Combining the layers

A trajectory is publishable when:

1. Within-patient monotonicity > 0.5
2. LOO pseudotime ρ > 0.9 (TimeAx)
3. At least one clinical concordance check is significant (Spearman, ANOVA, or log-rank)
4. Enrichment of trajectory features hits a coherent pathway

A trajectory is exploratory when 1–2 hold but 3–4 don't. Don't publish; keep iterating on preprocessing or covariates.

A trajectory is failed when 1 fails. Don't try to rescue with stronger normalization — go back to the data and ask whether you have enough timepoints per patient and whether the disease axis really runs along time.
