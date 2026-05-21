# Systemic sclerosis biology

Background for interpreting the GSE195452 demo. The same template applies to other autoimmune or fibrotic diseases — substitute the cell types and pathways.

## Disease overview

Systemic sclerosis (SSc, scleroderma) is a chronic connective-tissue disease characterised by:

- Skin and internal-organ fibrosis driven by activated fibroblasts.
- Vascular dysfunction (Raynaud's, pulmonary arterial hypertension).
- Autoimmunity (anti-Scl-70, anti-centromere autoantibodies).
- Heterogeneous clinical course: limited cutaneous (lcSSc) vs diffuse cutaneous (dcSSc).

Mortality is driven primarily by pulmonary involvement (ILD, PAH).

## Cell types in skin scRNA-seq

GSE195452 captures skin biopsy cells across SSc patients and healthy controls. Expected populations:

- **Fibroblasts** (the disease-driver): subdivides into resting and activated. Activated fibroblasts show high `COL1A1`, `COL3A1`, `ACTA2`, `POSTN`, `CCL2`, `TGFB1`.
- **Macrophages / myeloid**: pro-fibrotic M2-like (`CD163`, `MRC1`, `CCL18`, `SPP1`).
- **Endothelial**: capillary loss is a hallmark of SSc; expect reduced endothelial fraction and altered subtypes.
- **T cells**: skin-infiltrating CD4 + CD8 with Th2 / Th17 bias.
- **Keratinocytes**: basal, spinous, granular; abnormalities possible.
- **Mast cells, eosinophils**: occasional contributors.

## Disease-relevant pathways

Expect enrichment in:

- **TGF-β signaling** — master regulator of fibroblast activation.
- **ECM organization / collagen biosynthesis** — direct readout of fibrosis.
- **Interferon (type I) response** — IFN signature is a known SSc hallmark.
- **JAK-STAT** — downstream of IL-6 / IFNs.
- **Wnt signaling** — non-canonical Wnt5a in fibroblasts.
- **Hypoxia** — vascular dysfunction.
- **Complement cascade** — autoimmune component.

The pathway enrichment script will surface these in the relevant cell types if the analysis is working.

## Known therapeutic targets

For sanity-checking the ranking:

- **TGF-β family** (`TGFB1`, `TGFBR1/2`) — biology suggests strong target but failed therapeutically (fresolimumab Phase II missed); on-target safety is an issue.
- **IL-6 / IL-6R** (`IL6`, `IL6R`) — tocilizumab approved for SSc-ILD (focuSSced trial, 2020).
- **JAK** (`JAK1`, `JAK2`) — tofacitinib explored in SSc clinical trials.
- **PDGFR** (`PDGFRA`, `PDGFRB`) — nintedanib approved for SSc-ILD (multi-kinase inhibitor).
- **Fra-2 / AP-1** — preclinical interest as fibroblast master regulator.

## GWAS-implicated genes

Top loci from SSc GWAS meta-analyses (López-Isac et al. Nat Commun 2019; Coustet et al. Hum Mol Genet 2021):

- `IRF5`, `STAT4`, `BLK`, `BANK1` — B-cell / IFN signaling.
- `TNFAIP3`, `TNIP1` — NF-κB regulation.
- `IL12RB1`, `IL12RB2`, `IRAK1` — innate / Th1 immunity.
- `CTLA4` — T-cell co-stimulation.
- `IRF7`, `IFIH1` — type-I IFN response.
- `HLA class II` — antigen presentation.

**Key observation:** SSc GWAS hits are dominated by immune-cell genes, while the differentially expressed driver genes in skin biopsies are dominated by fibroblast-activation genes. The two are different gene sets in different cell types — both are real biology, both belong in the final report. The GWAS gene landscape plot bridges them.

## Subtypes

- **lcSSc** — distal extremity involvement, slower progression.
- **dcSSc** — proximal skin involvement, more visceral disease, worse prognosis.
- **Autoantibody-defined subsets:** anti-Scl-70 (dcSSc, ILD), anti-centromere (lcSSc, PAH), anti-RNA polymerase III (dcSSc, renal crisis).

If the dataset has subtype labels, run per-subtype DE comparisons separately; targets often differ.

## Caveats for interpretation

- **Skin biopsies miss the lung.** SSc-ILD is the major mortality driver; skin scRNA-seq does not capture lung biology.
- **Stage matters.** Early dcSSc (inflammatory) and late dcSSc (fibrotic) have different transcriptomic signatures.
- **Treatment effects.** Many patients are on immunosuppression at biopsy.

Document the cohort composition explicitly in the methods.

## Citations

1. Tabib T, Huang M, Morse N, et al. *Myofibroblast transcriptome indicates SFRP2hi fibroblast progenitors in systemic sclerosis skin.* Nat Commun 12:4384 (2021).
2. Apostolidis SA, Stifano G, Tabib T, et al. *Single-cell analysis identifies hyperactivated fibroblast-myeloid niches in scleroderma skin (GSE195452).* JCI Insight (2023).
3. López-Isac E, et al. *GWAS for systemic sclerosis identifies multiple risk loci.* Nat Commun 10:4955 (2019).
4. Khanna D, et al. *Tocilizumab in systemic sclerosis (focuSSced).* Lancet Respir Med 8:963–974 (2020).
5. Distler O, et al. *Nintedanib for systemic sclerosis-associated interstitial lung disease (SENSCIS).* N Engl J Med 380:2518–2528 (2019).
