# Burden BETA Interpretation Guide

How to read the sign and magnitude of a rare-variant burden BETA, what it tells you about therapeutic direction, and what extra caveats apply when the burden test aggregates missense variants rather than predicted loss-of-function (pLoF) variants.

---

## The core principle

A gene-level burden test collapses every qualifying rare variant in a gene into a single score per carrier and regresses the phenotype on that score. The output `BETA_Burden` is the estimated coefficient — the per-unit change in the phenotype (or in log-odds, for binary traits) associated with carrying the burden of rare variants.

For pLoF variants — stop-gain, frameshift, and essential splice-site disruptions — the variants are nearly guaranteed to reduce or abolish the gene's normal function. The burden BETA is therefore an estimate of what happens to the phenotype when gene function is lost. That makes BETA a direct read on therapeutic direction.

| Burden source | BETA sign | Loss-of-function effect on phenotype | Therapeutic hypothesis |
|---|---|---|---|
| pLoF | `BETA < 0` | Losing function **reduces** the phenotype | **Inhibit / antagonise** the target — a small molecule that mimics LoF should move the phenotype in the desired direction |
| pLoF | `BETA > 0` | Losing function **increases** the phenotype | **Activate / agonise** the target — the gene is protective, so restoring or boosting activity should help |

For continuous traits like BMI or LDL the BETA is in the trait's natural units. For binary disease traits the BETA is on the log-odds scale, so `BETA < 0` means LoF is protective against the disease.

---

## Missense aggregates: directionally suggestive only

Missense variants are heterogeneous. A single rare missense can be:

- **Loss-of-function** — destabilises the protein or disrupts a catalytic residue
- **Gain-of-function** — locks the protein in an active conformation
- **Neutral** — silent at the protein level

A burden test that collapses all rare missense variants in a gene reports the *average* effect across whatever mixture happens to be in the carriers. In practice that mixture is dominated by mildly damaging variants, so the BETA usually points the same way as the pLoF BETA. But the relationship is much noisier — and any one gene can be driven by a single recurrent gain-of-function variant.

The practical rule: **trust missense BETA only when it concordates with the pLoF BETA for the same gene**. A missense-only signal with no pLoF support should be labelled "directionally suggestive" and is not safe to act on without orthogonal evidence (drugs, mouse knockouts, expression).

| Missense BETA | Likely direction | Confidence |
|---|---|---|
| `BETA < 0` | Loss-of-function-like; inhibition is hypothesised | Moderate, downgrades to high when pLoF concordant |
| `BETA > 0` | Loss-of-function-like activation hypothesis, **or** gain-of-function pulling the signal up | Moderate, requires careful inspection of carrier-variant catalog |

---

## The concordance table

When a gene reaches significance under both annotation classes, comparing the two BETAs is the most valuable validation signal available without external data.

| pLoF direction | Missense direction | Concordance label | Interpretation |
|---|---|---|---|
| Inhibit (`β<0`) | Inhibit (`β<0`) | **Concordant** | High confidence: both classes agree the gene is permissive of the phenotype. Inhibition candidate |
| Activate (`β>0`) | Activate (`β>0`) | **Concordant** | High confidence: both classes agree the gene is protective. Activation candidate |
| Inhibit (`β<0`) | Activate (`β>0`) | **Discordant** | Investigate. Possible explanations: gain-of-function missense variants driving the missense signal, different protein domains being hit, dominant-negative effects |
| Activate (`β>0`) | Inhibit (`β<0`) | **Discordant** | Same as above with directions flipped. Do not flip the predicted direction blindly — present both and flag |
| Significant in one class only | — | **Partial** | Moderate confidence: rely on the available evidence and note the lack of cross-validation. pLoF-only is generally stronger than missense-only |

For high-confidence concordant calls the pipeline emits a `concordance.confidence = "high"` flag that downstream gene cards surface to readers.

---

## Effect size: practical magnitudes

Burden BETA magnitudes are usually small in absolute terms — a single loss-of-function carrier shifts a quantitative trait by a fraction of one phenotype standard deviation. Two rules of thumb:

- For continuous traits, `|BETA| > 0.5 SD` is a large effect; `0.2–0.5 SD` is modest; `< 0.1 SD` is small but can still be highly significant in a 500K-exome resource because of carrier counts.
- For binary traits, an `|OR|` of 2 (i.e. `|BETA|` on the log scale of `~0.7`) is large; OR of 1.3 (`BETA ~ 0.26`) is modest.

The skill's `effect_size` component takes the absolute value of the strongest annotation class's BETA and rescales against the resource's distribution; do not interpret raw BETA magnitudes across phenotypes without standardising.

---

## Safety considerations by direction

Translating a direction call into a programme requires safety pre-flight.

**Inhibition targets (pLoF BETA < 0)**

- Pharmacologically easier — most small molecules and antibodies are inhibitors.
- The critical safety question is whether complete LoF is tolerated. Check the gnomAD constraint metric — the loss-of-function observed-to-expected ratio. `oe > 0.6` (LoF tolerant) means natural LoF carriers exist and complete inhibition is plausible. `0.35 < oe < 0.6` is intermediate; partial inhibition or tissue-targeted approaches are reasonable. `oe < 0.35` (LoF intolerant) flags strong selection against LoF, and complete inhibition may carry serious safety risk — consider partial inhibition, allosteric modulation, or tissue-selective approaches.

**Activation targets (pLoF BETA > 0)**

- Pharmacologically harder — agonism is more challenging than antagonism, and small-molecule agonists are rarer than inhibitors.
- Modality strategies: small-molecule agonists for GPCRs and nuclear receptors; replacement therapy or gene therapy for enzyme-deficiency targets; mRNA replacement for secreted proteins; PROTACs reverse the usual logic (degrading an inhibitor of the activation pathway can functionally activate).
- Check the Open Targets `tractability` payload for the gene; many activation targets are flagged as `AB` (antibody) or `OT` (other modalities) rather than `SM` (small molecule).

---

## Putting it together: what the scoring code does with this

`scripts/confidence_scoring.py` implements the following logic per gene:

1. **Pick the dominant annotation class** — the one with the lower p-value.
2. **Set `direction`** from the BETA sign of that class (`inhibit` if BETA < 0, `activate` if BETA > 0).
3. **If both classes are significant**, look up the concordance label in the table above and set `concordance_confidence`.
4. **Score the rank components** — p-value strength, effect size, variant-class support (pLoF gets a bonus over missense-only), and pathway convergence.
5. **Apply the Open Targets direction-concordance bonus** if the drug actionType or OT genetic direction supports the BETA-derived hypothesis.
6. **Populate the annotation-only components** — LoF tolerance, tractability, tissue expression, mouse phenotypes, clinical validation, locus-to-gene, eQTL support, literature, clinical trial precedent — for the gene card and for downstream filtering, but **not** for the rank.

The dominant rule is: **genetic evidence drives the rank; everything else is context**. That is intentional and not negotiable without an explicit decision to change it.
