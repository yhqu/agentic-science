# Therapeutic Mechanism Taxonomy

The classifier checks each intervention against an ordered list of mechanism rules. The first matching rule wins. This note documents the IBD taxonomy that ships with the skill; other indications live in `disease_configs/*.yaml`.

## Mechanism classes (IBD)

### Anti-TNF

- Block tumour necrosis factor alpha (TNFα).
- Approved drugs: infliximab (Remicade), adalimumab (Humira), certolizumab pegol (Cimzia), golimumab (Simponi).
- Biosimilars: CT-P13 (Remsima/Inflectra), SB2 (Renflexis), and many more.
- First biologic class for IBD; mature market with heavy biosimilar competition.

### Anti-IL-12/23 (p40)

- Block the shared p40 subunit of IL-12 and IL-23.
- Drug: ustekinumab (Stelara).
- Hits both the Th1 (IL-12) and Th17 (IL-23) pathways. Broader than p19-selective agents.

### Anti-IL-23 (p19)

- Selectively block the IL-23 p19 subunit; spares the IL-12/Th1 axis.
- Key drugs: risankizumab (Skyrizi, AbbVie), guselkumab (Tremfya, J&J), mirikizumab (Omvoh, Eli Lilly), brazikumab (AstraZeneca).
- Hot mechanism class with several Phase 3 programs running in parallel.

### JAK inhibitor

- Small molecules blocking Janus kinase signalling (JAK1, JAK2, JAK3, TYK2).
- Drugs: tofacitinib (Xeljanz, Pfizer, pan-JAK), upadacitinib (Rinvoq, AbbVie, JAK1-selective), filgotinib (Jyseleca, Galapagos / Gilead, JAK1-selective), deucravacitinib (BMS, TYK2-selective).
- Oral. Safety monitoring required (cardiovascular events, infections, malignancy).

### Anti-integrin

- Block leukocyte trafficking to the gut via integrin receptors.
- Drugs: vedolizumab (Entyvio, Takeda, gut-selective α4β7), natalizumab (Tysabri, α4-integrin), etrolizumab (Roche, α4β7/αEβ7), ontamalimab (anti-MAdCAM-1).
- Gut-selectivity is attractive on safety grounds.

### S1P modulator

- Modulate sphingosine-1-phosphate receptors to sequester lymphocytes in lymph nodes.
- Drugs: ozanimod (Zeposia, BMS), etrasimod (Velsipity, Pfizer/Arena).
- Oral, non-JAK; a growing class.

### Anti-TL1A

- Block TNF-like ligand 1A (TL1A / TNFSF15).
- Programs: duvakitug (PRA023, Sanofi/Prometheus origin), tulisokibart (MK-7240, Merck/MSD), TEV-48574 (Teva).
- Emerging target; potential anti-fibrotic benefit unique among IBD mechanisms.

### Cell therapy

- Autologous or allogeneic cell-based therapies (MSCs, Tregs).
- Mostly early-phase for perianal Crohn's fistulas.

### Microbiome / FMT

- Fecal microbiota transplant or defined microbial consortia.
- Active research area; several defined-consortium products in trials.

### Anti-IL-6

- Block IL-6 or its receptor.
- Drug: olamkicept (sgp130Fc) — selective trans-signalling blocker.

### PDE4 inhibitor

- Reduce intracellular cAMP degradation, dampening inflammatory signalling.
- Drug: apremilast (Otezla). Mostly studied in psoriasis / psoriatic arthritis; limited IBD data.

### Anti-IL-36

- Block IL-36 receptor signalling (IL-1 superfamily).
- Drugs: spesolimab (Spevigo, Boehringer Ingelheim), imsidolimab.
- Emerging; approved for generalized pustular psoriasis, under investigation in IBD.

### GLP-1 / metabolic

- GLP-1 receptor agonists and related metabolic modulators with possible anti-inflammatory co-benefits.
- Drugs: semaglutide (Ozempic/Wegovy), tirzepatide (Mounjaro), liraglutide.
- IBD trials explore co-benefits in obese patients.

### Anti-p19/TL1A bispecific

- Bispecific antibodies hitting IL-23 p19 and TL1A in a single molecule.
- Very early stage; merges the two hottest emerging IBD targets.

## Classification priority

The classifier walks the list below in order, returning on the first match. Most-specific rules come first to avoid ambiguous fallbacks.

1. Anti-TL1A (unique drug names, low ambiguity)
2. Anti-IL-23 (p19) (specific drugs)
3. Anti-IL-12/23 (p40) (ustekinumab only)
4. Anti-TNF
5. JAK inhibitor
6. Anti-integrin
7. S1P modulator
8. Anti-IL-6
9. PDE4 inhibitor
10. Anti-IL-36
11. GLP-1 / metabolic
12. Anti-p19/TL1A bispecific
13. Cell therapy
14. Microbiome / FMT
15. Other Biologic (fallback for `BIOLOGICAL` interventions)
16. Small Molecule (Other) (fallback for `DRUG` interventions)
17. Non-pharmacological (`DEVICE`, `BEHAVIORAL`, `OTHER`)
18. Unclassified (no intervention info)

## Writing a config for a new disease

Create `disease_configs/<disease>.yaml` with the following keys:

```yaml
disease_id: oncology
disease_name: Oncology
disease_short: Onc
default_conditions:
  - Cancer
  - Carcinoma
mechanisms:
  - name: Anti-PD-1/PD-L1
    drug_names: [pembrolizumab, nivolumab, atezolizumab, durvalumab]
    keywords: [pd-1, pd-l1, programmed death]
    brief: Checkpoint inhibitors targeting PD-1 or PD-L1
  - name: Anti-CTLA-4
    drug_names: [ipilimumab, tremelimumab]
    keywords: [ctla-4, ctla4]
indication_categories:
  Solid: [breast, lung, colon]
  Hematologic: [leukaemia, lymphoma, myeloma]
highlight_mechanisms:
  - Anti-PD-1/PD-L1
highlight_sponsors:
  - Merck
  - Bristol-Myers Squibb
```

The classifier's `configure(config)` function picks this up. Order rules from most-specific to least-specific just as in the IBD list above; ambiguous matches go to the last matching class.
