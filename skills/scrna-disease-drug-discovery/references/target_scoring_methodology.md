# Target Scoring Methodology

The composite score combines six per-gene signals into a single priority value. Use `score_targets_simple()` — do not roll your own scorer. The wrapper applies adaptive reweighting and the convergence bonus, which custom scorers routinely miss.

## Components

| Component                  | Default weight | Source                                  |
| -------------------------- | -------------- | --------------------------------------- |
| Differential expression    | 0.20           | per-cell-type pseudobulk DE             |
| Pathway centrality         | 0.15           | GSEA leading-edge membership            |
| L–R involvement            | 0.15           | LIANA disease-specific interactions     |
| Cell-type specificity      | 0.10           | Tau across DE cell types                |
| Genetic evidence           | 0.25           | Open Targets + GeneBass + TWAS + eQTL   |
| Druggability               | 0.15           | Open Targets tractability + drugs       |

Weights sum to 1.0.

### DE score

For each gene, sum over cell types where the gene is significantly DE (padj < 0.05, |log2FC| > 0.25):

`raw = Σ ct  (−log10(padj_ct) × min(|log2FC_ct|, 5))`

Cap raw at 50, divide to normalize to [0, 1]. Add a 1.15× bonus if the gene is DE in ≥ 3 cell types (broad disease relevance).

### Pathway score

For each gene, sum |NES| across all FDR<0.05 pathways whose leading-edge list contains the gene. Normalize by capping at 10. NES weighting (rather than count weighting) prefers genes in strongly-enriched programs over genes in many weakly-enriched ones.

### L–R score

For each gene, find disease-specific L–R interactions where the gene is the ligand or receptor. Use the best (minimum) consensus rank, normalized to [0, 1] (1 = best rank). A 1.1× cross-compartment bonus applies when the gene bridges biologically distant compartments (e.g., immune ↔ stromal) — recognized by source/target cell type compartment labels.

### Cell-type specificity score

Tau-like specificity over DE effect sizes:

`tau = Σ (1 − |lfc_ct| / max|lfc|) / (N_ct − 1)`

Closer to 1 = more specific. We map this to (1 − τ × 0.5), so highly specific genes get ~ 0.5 baseline but very broadly DE genes get higher (up to 1). The intent is a moderate specificity preference — pan-cell-type genes get partial credit, single-cell-type genes get partial credit, and the moderate middle wins.

### Genetic score

Weighted average across sources where available:

`gscore = 0.45·GWAS + 0.20·burden + 0.15·TWAS + 0.10·eQTL + 0.10·L2G`

Each source is normalized to [0, 1] before combining. Missing sources are dropped and the remaining weights are renormalized so the score is always in [0, 1].

### Druggability score

From Open Targets:

`drug = 0.4·tractability_breadth + 0.3·max_drug_phase + 0.3·(1 − LOEUF)`

- `tractability_breadth`: fraction of tractability modalities flagged positive (small molecule, antibody, PROTAC, etc.).
- `max_drug_phase`: highest clinical phase of known drugs (0–4), normalized to [0, 1].
- `LOEUF`: gnomAD loss-of-function observed/expected upper bound — lower is more constrained, so higher target value.

## Composite

`composite = Σ w_i × score_i`

then capped at 1.0.

### Convergence bonus

If the gene has BOTH `genetic_score > 0` AND `de_score > 0`, multiply composite by 1.2 (cap at 1.0). This rewards targets supported by independent lines of evidence — the hardest evidence to ignore.

### Adaptive reweighting

If a component is entirely unavailable (e.g., L–R analysis didn't run, or Open Targets returned nothing), its weight is set to 0 and the remaining weights are renormalized so they sum to 1. This keeps composite scores comparable across runs where different analyses succeeded.

## Priority tiers

| Composite ≥ | Tier   |
| ----------- | ------ |
| 0.55        | HIGH   |
| 0.35–0.55   | MEDIUM |
| < 0.35      | LOW    |

These thresholds are calibrated for the demo dataset. For a much smaller cohort or a very narrow contrast, raw scores will trend lower — the tier labels are still useful for ranking but the absolute "HIGH" / "LOW" interpretation should be tied to the convergence flag and biological priors.

## Why this composition?

The weights weren't tuned by gridsearch. They reflect a few prior commitments:

1. **Genetic evidence is the most prior-rich.** Human genetics directly implicates causation, not just association. 0.25 reflects that.
2. **Transcriptomic evidence (DE + pathway + LR + specificity) sums to 0.60.** It dominates only when genetic / druggability evidence is missing — which the adaptive reweighting handles.
3. **Druggability at 0.15.** Necessary but not sufficient. A highly druggable gene with no biological evidence shouldn't rank highly; a poorly druggable gene with strong biology might still warrant follow-up (drug discovery vs antisense / RNA).
4. **Convergence bonus = 1.2× is conservative.** We could have used 1.5×; 1.2× still meaningfully reorders the top of the list without making the bonus dominate.

If you change weights, document them in the report. Composite scores are not comparable across schemes.

## Citations

The composite-scoring approach loosely follows:

1. Carss KJ, et al. *Using human genetics to improve safety assessment of therapeutics.* Nat Rev Drug Discov 22:145–162 (2023).
2. Nelson MR, et al. *The support of human genetic evidence for approved drug indications.* Nat Genet 47:856–860 (2015).
3. King EA, Davis JW, Degner JF. *Are drug targets with genetic support twice as likely to be approved? Revised estimates of the impact of genetic support for drug mechanisms on the probability of drug approval.* PLoS Genet 15:e1008489 (2019).
