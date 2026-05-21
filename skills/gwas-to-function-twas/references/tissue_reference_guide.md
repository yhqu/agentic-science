# Trait-to-tissue mapping

When you cannot afford a partitioned-LDSC tissue selection run, fall back to the biology-driven table below. The mapping is intentionally conservative: pick the top 3–5 entries per trait category, defer to LDSC for anything ambiguous, and document the choice in the report.

GTEx v8 tissue names use the canonical underscore-separated form (e.g. `Heart_Left_Ventricle`, not "Heart - Left Ventricle"). These match the file naming convention in PredictDB MASHR weight sets.

## Cardiovascular

| Trait family | Tissues (priority order) |
|---|---|
| Coronary artery disease, myocardial infarction | Artery_Coronary, Heart_Left_Ventricle, Heart_Atrial_Appendage, Artery_Aorta, Artery_Tibial |
| Heart failure | Heart_Left_Ventricle, Heart_Atrial_Appendage, Artery_Coronary, Adipose_Visceral_Omentum |
| Atrial fibrillation | Heart_Atrial_Appendage, Heart_Left_Ventricle, Nerve_Tibial |
| Hypertension, blood pressure | Artery_Aorta, Artery_Tibial, Kidney_Cortex, Adrenal_Gland |
| Aortic disease | Artery_Aorta, Artery_Coronary |
| Venous thromboembolism | Liver, Whole_Blood, Artery_Aorta |

## Metabolic / endocrine

| Trait family | Tissues |
|---|---|
| LDL / HDL / triglycerides | Liver, Adipose_Subcutaneous, Adipose_Visceral_Omentum |
| Type 2 diabetes, glycaemic | Pancreas, Liver, Adipose_Subcutaneous, Muscle_Skeletal, Adipose_Visceral_Omentum |
| Body composition, BMI, WHR | Adipose_Subcutaneous, Adipose_Visceral_Omentum, Muscle_Skeletal, Brain_Hypothalamus |
| Thyroid function | Thyroid, Pituitary |
| Adrenal disorders | Adrenal_Gland |
| Bone density, osteoporosis | Muscle_Skeletal, Adipose_Subcutaneous, Whole_Blood |

## Immune-mediated

| Trait family | Tissues |
|---|---|
| Inflammatory bowel disease | Small_Intestine_Terminal_Ileum, Colon_Transverse, Whole_Blood, Cells_EBV-transformed_lymphocytes |
| Rheumatoid arthritis | Whole_Blood, Cells_EBV-transformed_lymphocytes, Spleen |
| Multiple sclerosis | Whole_Blood, Brain_Cortex, Spleen |
| Asthma, allergic disease | Lung, Whole_Blood |
| Systemic lupus | Whole_Blood, Cells_EBV-transformed_lymphocytes, Spleen, Kidney_Cortex |

## Neurological / psychiatric

| Trait family | Tissues |
|---|---|
| Alzheimer's | Brain_Cortex, Brain_Hippocampus, Brain_Frontal_Cortex_BA9, Whole_Blood |
| Parkinson's | Brain_Substantia_nigra, Brain_Putamen_basal_ganglia, Brain_Caudate_basal_ganglia |
| Multiple sclerosis (covered above) | — |
| Stroke (ischaemic) | Artery_Coronary, Brain_Cortex, Whole_Blood |
| Schizophrenia | Brain_Frontal_Cortex_BA9, Brain_Anterior_cingulate_cortex_BA24, Brain_Caudate_basal_ganglia, Brain_Putamen_basal_ganglia, Brain_Nucleus_accumbens_basal_ganglia |
| Bipolar | Brain_Frontal_Cortex_BA9, Brain_Anterior_cingulate_cortex_BA24, Brain_Hippocampus |
| Major depressive | Brain_Frontal_Cortex_BA9, Brain_Hippocampus, Brain_Hypothalamus |
| Migraine | Brain_Cortex, Artery_Coronary, Nerve_Tibial |
| Pain | Brain_Cortex, Nerve_Tibial, Brain_Spinal_cord_cervical_c-1 |

## Renal / urinary

| Trait family | Tissues |
|---|---|
| CKD / eGFR | Kidney_Cortex, Kidney_Medulla |
| Urolithiasis | Kidney_Cortex, Liver |

## Respiratory

| Trait family | Tissues |
|---|---|
| COPD, FEV1, FVC | Lung, Whole_Blood |
| Idiopathic pulmonary fibrosis | Lung, Whole_Blood |

## Gastrointestinal / hepatic

| Trait family | Tissues |
|---|---|
| NAFLD / liver enzymes | Liver, Adipose_Visceral_Omentum, Adipose_Subcutaneous |
| Inflammatory bowel disease (covered above) | — |
| Coeliac disease | Small_Intestine_Terminal_Ileum, Whole_Blood |
| Gallstones | Liver, Adipose_Visceral_Omentum |

## Reproductive

| Trait family | Tissues |
|---|---|
| Endometriosis, fibroids | Uterus, Ovary |
| Polycystic ovary syndrome | Ovary, Adipose_Visceral_Omentum, Adipose_Subcutaneous |
| Prostate (BPH, cancer) | Prostate |
| Testis (azoospermia, etc.) | Testis |

## Skin

| Trait family | Tissues |
|---|---|
| Psoriasis | Skin_Sun_Exposed_Lower_leg, Skin_Not_Sun_Exposed_Suprapubic, Whole_Blood |
| Atopic dermatitis | Skin_Sun_Exposed_Lower_leg, Whole_Blood |

## Cancer

| Trait family | Tissues |
|---|---|
| Breast cancer | Breast_Mammary_Tissue, Whole_Blood, Adipose_Subcutaneous |
| Prostate cancer | Prostate, Whole_Blood |
| Colorectal cancer | Colon_Transverse, Colon_Sigmoid, Small_Intestine_Terminal_Ileum |
| Lung cancer | Lung, Whole_Blood |
| Lymphoma, leukaemia | Whole_Blood, Spleen, Cells_EBV-transformed_lymphocytes |

## When the table fails you

Two cases regularly require deviation from the table:

- **Trait spans many tissues** (e.g. type 2 diabetes affects pancreas, liver, adipose, muscle). Run S-MultiXcan across all 54 tissues, then drill into the top-ranked tissue(s) with COLOC.
- **Trait is acting through circulating proteins or hormones**. Use the tissue that secretes the protein (liver for IGF-1, adipose for leptin, etc.) rather than the disease end-organ.

In both cases, document the deviation in the SKILL output report.

## Why not just always do all 54 tissues?

S-MultiXcan covers that case, but per-tissue TWAS retains useful information that S-MultiXcan loses (tissue-specific direction, p-value, R²). For target prioritisation, you want **both** the cross-tissue overview and a focused per-tissue analysis on the most relevant tissue. The per-tissue COLOC step in this skill assumes a focused tissue choice; running it for all 54 in parallel is feasible but expensive.

## Source

GTEx tissue list current as of GTEx v8 (Aguet et al., *Science* 2020). For the canonical list of 54 tissues with sample sizes, see <https://gtexportal.org/home/tissueSummaryPage>.
