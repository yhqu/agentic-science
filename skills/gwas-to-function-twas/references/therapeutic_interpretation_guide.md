# Therapeutic interpretation

This skill produces a label for each prioritised gene: **INHIBIT** or **ACTIVATE**. The rule itself is two-by-two arithmetic, but turning a TWAS Z-score into a defensible drug-target hypothesis takes more than the sign. This guide spells out the rules, the consistency checks, and the situations where the rule must yield to biology.

## The rule

Let:

- *β* = TWAS effect estimate (or equivalently, the sign of the Z-score).
- **Trait direction** = `risk` (higher trait value is bad), `protective` (higher trait value is good), or `quantitative` (no clinical direction declared).

Then:

| Trait direction | β > 0 | β < 0 |
|---|---|---|
| risk | INHIBIT | ACTIVATE |
| protective | ACTIVATE | INHIBIT |
| quantitative | unspecified — declare direction first | unspecified |

Read: *for a risk trait, higher predicted expression that increases risk implies the gene should be inhibited; higher predicted expression that decreases risk (protective effect) implies the gene should be activated.*

`interpret_therapeutic_direction.py` implements this rule and adds a default drug-modality menu per direction:

- **INHIBIT** → small-molecule inhibitor, antagonist, antibody, siRNA/ASO, PROTAC, CRISPR-i.
- **ACTIVATE** → small-molecule agonist, allosteric activator, gene therapy, mRNA, AAV overexpression, CRISPR-a.

These are suggestions; the right modality depends on the protein class (kinase, GPCR, transcription factor, secreted protein, …), tissue accessibility, and developability concerns.

## Confidence layering

The TWAS sign alone is not enough. Stack four layers of evidence:

1. **TWAS direction** (β sign in the focal tissue).
2. **Implied direction from eQTL × GWAS at the lead SNP.** The product of (eQTL beta) × (GWAS beta) must agree with the TWAS direction. Disagreement points to LD artefact or a complex multi-eQTL architecture.
3. **Cis-MR direction.** If a separate cis-MR run yields a beta of the opposite sign, treat the call as low-confidence.
4. **Colocalisation PP4.** PP4 > 0.8 is the threshold for "shared causal variant" — without it, the TWAS hit is not safely attributable to the candidate gene.

`multilayer_direction_analysis.py` automates the consistency check and labels each gene `high`, `medium`, or `low` confidence:

| Confidence | Condition |
|---|---|
| **high** | All layers consistent; PP4 > 0.8; \|Z\| > 3. |
| **medium** | Layers consistent but at least one of PP4 / \|Z\| is borderline. |
| **low** | Any layer disagrees, or PP4 < 0.5. |

Treat low-confidence calls as exploratory hypotheses, not as advance-to-validation decisions.

## When the rule needs adjustment

**Sign-flipping mediators.** If gene X regulates gene Y and the TWAS for X is significant only because of Y, the INHIBIT/ACTIVATE call for X may invert the desired effect. Run a TWAS conditional on Y if both are co-locating.

**Direction depends on disease state.** Some genes have opposite effects in different stages of disease (e.g. IL-6 acutely vs chronically). Annotate the GWAS phenotype precisely — "any CAD" and "post-MI CAD" can disagree.

**Binary outcomes with very low prevalence.** Liability-scale effect estimates can flip sign when extreme penetrance modifies disease ascertainment. Convert log-OR estimates to risk-difference predictions before drawing modality conclusions.

**Pleiotropic loci (APOE, FTO, HLA).** A positive TWAS may reflect an off-target gene in LD. Always re-run COLOC and inspect single-cell expression before claiming the focal gene is the causal target.

**Cis-MR vs trans-MR.** For drug-target hypotheses, only cis-MR is appropriate. Trans-MR mixes confounded effects through unobserved mediators.

## Drug-modality decision aids

For each surviving candidate, ask:

- **Is the protein secreted or extracellular?** If yes, antibody / antagonist becomes attractive.
- **Is the protein an enzyme?** Small-molecule active-site inhibitor is the default.
- **Is the protein a transcription factor or chromatin regulator?** Direct chemical inhibition is hard; consider degraders (PROTAC, molecular glue) or upstream signalling targets.
- **Is the protein an ion channel?** Existing small-molecule and antibody approaches.
- **Is the protein an unfolded/intrinsically disordered region?** Likely undruggable by classical means; consider RNA-based modalities (ASO, siRNA, mRNA).

The `druggability_scoring.py` script captures part of this via the protein-class score, but the modality choice is a wet-bench / chemistry call.

## Worked example: IL6R

- GWAS: coronary artery disease (risk).
- TWAS Z-score in `Whole_Blood`: +4.6.
- eQTL lead SNP: positive eQTL × positive GWAS effect → implied TWAS sign positive (agrees).
- cis-MR: IVW β = +0.42 (p < 1e-30), no heterogeneity, Steiger correct.
- COLOC PP4 = 0.95.

Calls: **INHIBIT**, high confidence. Drug modality: monoclonal antibody (tocilizumab is the existing example). Rationale: higher IL6R expression increases CAD risk; reducing IL6R activity should reduce risk. Consistent with the CANTOS trial of canakinumab.

## Worked example: APOE in Alzheimer's

- GWAS: late-onset Alzheimer's (risk).
- TWAS Z-score in `Brain_Cortex`: −4.2.
- eQTL × GWAS direction: negative × negative → implied positive (disagrees with the marginal TWAS sign).
- COLOC PP4: high.
- cis-MR: heterogeneous, intercept p < 0.05 — flag pleiotropic.

Calls: **ACTIVATE** is the naïve rule, **but** the layer disagreement, well-known pleiotropy of the APOE locus, and the cis-MR concerns drop confidence to low. The right action is not to write a target memo but to read the APOE-isoform literature and decide whether the TWAS is hitting APOE per se or an LD-linked gene.

## Reporting language

When you write up a recommendation, lead with the direction call, then the confidence, then the caveats:

> *IL6R* (Whole_Blood, TWAS Z = +4.6, COLOC PP4 = 0.95, cis-MR IVW β = +0.42 p < 1e-30): **INHIBIT** at high confidence. Higher *IL6R* expression is associated with increased CAD risk through a colocalised, consistently directional signal. Monoclonal-antibody and small-molecule antagonist modalities are tractable.

Never report only the Z-score sign without the multi-layer check; never claim a target without an explicit confidence label and a named drug modality.
