# Extraction Dictionaries — Cell Lines, Animal Models, Assays, Endpoints

The extraction pipeline uses keyword dictionaries against abstract text. This document lists the dictionaries, their sources, and known gaps. Augment them when a target's literature uses domain-specific terms.

---

## In vitro indicators (whether the paper has in vitro work)

Triggers presence of `in_vitro = true`:

- `cell line`, `cell lines`, `cell culture`, `in vitro`, `cultured cells`
- `transfect`, `transduct`, `knockdown`, `overexpress`, `overexpression`
- `siRNA`, `shRNA`, `CRISPR`, `sgRNA`
- `co-culture`, `monolayer`, `spheroid`, `organoid`

---

## Cell line names

Curated list, organized by tissue. Add aliases when needed (case-insensitive matching is handled separately).

### Breast cancer
MCF-7, MCF7, MDA-MB-231, MDA-MB-468, T47D, BT-474, BT474, BT-549, BT549, MDA-MB-453, CAL-51, HCC1937, HCC1806, SK-BR-3, SKBR3, ZR-75, 4T1, EMT6.

### Cervix
HeLa.

### Kidney / HEK
HEK293, HEK-293, 293T, HEK293T.

### Lung
A549, H1299, H460, H1975, PC9, HCC827.

### Colon
HCT116, HT29, SW480, SW620, LoVo, Caco-2.

### Glioma
U87, U251, T98G, LN229.

### Prostate
PC3, PC-3, LNCaP, DU145, 22Rv1, VCaP.

### Leukemia / Lymphoid
K562, HL60, HL-60, Jurkat, THP-1, U937.

### Liver
HepG2, Hep3B, Huh7, SMMC-7721.

### Pancreas
PANC-1, MiaPaCa-2, BxPC-3, AsPC-1.

### Melanoma
A375, SK-MEL-28, B16, B16F10.

### Ovary
OVCAR3, SKOV3, A2780.

### Other rodent / utility
CHO, NIH3T3, 3T3, COS-7, RAW264.7, RAW 264.7, J774.

### Lymphoma
Raji, Ramos, Daudi.

### Neuron
SH-SY5Y, Neuro-2a, N2a.

### Augmenting

Add a new line by appending to `CELL_LINE_NAMES` in `scripts/extract_experiments.py`. Use the canonical name and common spelling variants.

---

## In vivo indicators

Triggers `in_vivo = true`:

- `in vivo`, `mouse`, `mice`, `murine`, `rat`, `rats`
- `xenograft`, `allograft`, `PDX`, `patient-derived xenograft`
- `orthotopic`, `subcutaneous`, `tumor-bearing`
- `nude mice`, `BALB/c`, `C57BL/6`, `SCID`, `NSG`, `NOD`
- `transgenic`, `knockout mice`, `knock-in`
- `animal model`, `animal experiment`, `preclinical model`

Caveat: "in vivo" sometimes appears in in vitro papers as background language ("...as previously demonstrated in vivo..."). The keyword match is conservative — verify any high-stakes classification.

---

## Animal model categories

| Category | Keywords |
|---|---|
| Xenograft | `xenograft`, `subcutaneous tumor`, `subcutaneous implant`, `orthotopic implant`, `orthotopic model`, `human tumor`, `nude mice xenograft` |
| PDX | `PDX`, `patient-derived xenograft`, `patient-derived model` |
| Syngeneic | `syngeneic`, `allograft`, `immunocompetent`, `4T1`, `CT26`, `B16`, `MC38`, `LLC`, `EMT6` |
| Transgenic / GEMM | `transgenic`, `knockout`, `knock-in`, `conditional knockout`, `Cre-lox`, `GEMM`, `genetically engineered` |
| Metastasis | `metastasis model`, `tail vein injection`, `intracardiac`, `metastatic`, `lung metastasis`, `liver metastasis`, `spontaneous metastasis` |

---

## In vitro assay categories

| Category | Keywords |
|---|---|
| Viability | `viability`, `MTT`, `CCK-8`, `CCK8`, `WST`, `cell counting`, `CellTiter`, `MTS`, `XTT`, `alamarBlue`, `resazurin`, `cytotoxicity`, `IC50`, `EC50`, `dose-response` |
| Proliferation | `proliferation`, `colony formation`, `clonogenic`, `BrdU`, `EdU`, `Ki-67`, `Ki67`, `cell growth`, `growth curve`, `doubling time` |
| Apoptosis | `apoptosis`, `annexin`, `caspase`, `TUNEL`, `cell death`, `sub-G1`, `programmed cell death`, `Bcl-2`, `BAX`, `cleaved PARP`, `cytochrome c release` |
| Migration / invasion | `migration`, `invasion`, `wound healing`, `transwell`, `Boyden`, `scratch assay`, `chemotaxis`, `Matrigel` |
| Gene expression | `qPCR`, `RT-PCR`, `real-time PCR`, `qRT-PCR`, `mRNA expression`, `RNA-seq`, `RNAseq`, `transcriptom`, `gene expression`, `Northern blot` |
| Protein analysis | `Western blot`, `immunoblot`, `ELISA`, `immunoprecipitation`, `phosphorylation`, `Co-IP`, `pull-down`, `mass spectrometry`, `proteomics`, `immunofluorescence` |
| Flow cytometry | `flow cytometry`, `FACS`, `cell cycle`, `cell sorting`, `intracellular staining`, `surface marker` |
| Reporter | `luciferase`, `reporter assay`, `GFP`, `fluorescent reporter`, `dual-luciferase` |
| Cell signaling | `signaling assay`, `phospho-`, `kinase activity`, `kinase assay`, `pathway activation assay`, `phosphoproteomics` |

---

## In vivo endpoint categories

| Category | Keywords |
|---|---|
| Tumor growth | `tumor volume`, `tumor growth`, `tumor weight`, `tumor size`, `tumor regression`, `tumor inhibition`, `anti-tumor`, `tumor growth inhibition`, `TGI` |
| Survival | `survival`, `overall survival`, `Kaplan-Meier`, `median survival`, `survival rate`, `lifespan` |
| Biomarker | `biomarker`, `serum level`, `plasma level`, `circulating`, `pharmacodynamic`, `PD marker` |
| Imaging | `bioluminescence`, `in vivo imaging`, `PET`, `MRI`, `CT scan`, `IVIS`, `fluorescence imaging`, `ultrasound` |
| Histology | `histology`, `immunohistochemistry`, `IHC`, `H&E`, `histopathology`, `tissue staining`, `TUNEL staining` |
| Pharmacokinetics | `pharmacokinetic`, `PK`, `half-life`, `bioavailability`, `AUC`, `Cmax`, `clearance`, `distribution` |
| Toxicity | `toxicity`, `body weight`, `adverse`, `tolerability`, `maximum tolerated dose`, `MTD`, `safety`, `organ toxicity` |

---

## Finding direction keywords

Direction language flagged in extraction (helps narrative synthesis):

- `significantly`, `inhibited`, `reduced`, `suppressed`, `attenuated`
- `enhanced`, `increased`, `promoted`, `induced`, `abolished`
- `demonstrated`, `showed`, `revealed`, `observed`
- `decreased`, `elevated`, `impaired`, `restored`, `abrogated`
- `potentiated`, `synergistic`, `additive`, `antagonistic`

---

## Known gaps

- **Antibody-drug conjugates:** ADC-specific assays (DAR characterization, bystander killing) are under-captured.
- **CAR-T / cell therapy:** in vivo models for cell therapies (HSPC reconstitution, GvHD models) need separate keywords.
- **Pediatric models:** pediatric PDX collections (PROVOC, PPTC) not in the dictionary.
- **Non-rodent models:** zebrafish, drosophila preclinical models are not classified.
- **Computational models:** in silico studies often classified as "unclassified".

When extraction misses a domain you care about, add the keyword category and re-run.

---

## Editing the dictionaries

Both dictionaries live in `scripts/extract_experiments.py` as top-level Python lists or dicts. Edit, save, re-run. The change applies to subsequent extractions on the same CSV without re-searching.

---

## References

- Wishart DS et al. *DrugBank: a knowledgebase for drugs, drug actions and drug targets.* Nucleic Acids Res 2008;36:D901–D906 (provides drug-class taxonomy).
- Cellosaurus — comprehensive cell-line catalogue. https://www.cellosaurus.org.
- Jackson Laboratory mouse strain database. https://www.jax.org.
