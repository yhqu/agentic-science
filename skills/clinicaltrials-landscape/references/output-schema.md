# Output Schema Reference

Every column produced by the workflow, plus the dict shape of `analysis_object.pkl`.

## Compiled trials (`trials_all.csv`)

### Core fields

| Column | Type | Description |
|--------|------|-------------|
| `nct_id` | str | ClinicalTrials.gov NCT identifier |
| `brief_title` | str | Brief study title |
| `official_title` | str | Full official study title |
| `lead_sponsor` | str | Sponsor name as returned by the API |
| `sponsor_normalized` | str | Canonicalized sponsor (e.g. "Takeda" for Millennium) |
| `sponsor_class` | str | INDUSTRY / NIH / OTHER / etc. |
| `is_industry` | bool | True iff `sponsor_class == "INDUSTRY"` |
| `mechanism` | str | Mechanism class from the classifier |
| `drug_names_str` | str | Semicolon-separated raw drug names |
| `drug_names_normalized_str` | str | Semicolon-separated canonical drug names |
| `phase_normalized` | str | e.g. "Phase 1", "Phase 2/3" |
| `phase_numeric` | float | Sortable numeric phase: 1, 1.5, 2, 2.5, 3, 4 |
| `overall_status` | str | RECRUITING, ACTIVE_NOT_RECRUITING, … |
| `conditions_str` | str | Semicolon-separated conditions |
| `enrollment` | int / NaN | Raw target enrollment |
| `start_date` | str | Trial start (YYYY-MM or YYYY-MM-DD) |
| `start_year` | int / NaN | Extracted start year |
| `completion_date` | str | Expected primary or final completion |
| `study_type` | str | INTERVENTIONAL or OBSERVATIONAL |

### Enrollment quality

| Column | Type | Description |
|--------|------|-------------|
| `is_pharmacological` | bool | INTERVENTIONAL with a classified mechanism |
| `enrollment_clean` | float / NaN | Enrollment capped at 50,000 |
| `enrollment_outlier` | bool | True if enrollment > 50,000 (registries, mega-studies) |

### Geography

| Column | Type | Description |
|--------|------|-------------|
| `countries_str` | str | Semicolon-separated trial countries |
| `n_countries` | int | Number of distinct countries |
| `regions_str` | str | Semicolon-separated regions (mapped from countries) |

### Study design

| Column | Type | Description |
|--------|------|-------------|
| `allocation` | str | RANDOMIZED, NON_RANDOMIZED, … |
| `masking` | str | DOUBLE, SINGLE, NONE, QUADRUPLE |
| `intervention_model` | str | PARALLEL, CROSSOVER, SINGLE_GROUP |
| `study_design_category` | str | Derived: "RCT Double-Blind", "Single-Arm", "Observational", … |

### Arms and comparators

| Column | Type | Description |
|--------|------|-------------|
| `has_placebo_arm` | bool | Trial has a placebo arm |
| `has_active_comparator` | bool | Trial has an active-comparator arm |
| `is_head_to_head` | bool | Active comparator + experimental arm both present |
| `n_arms` | int | Number of arms |
| `is_combination` | bool | ≥2 active drug interventions |

### Endpoints

| Column | Type | Description |
|--------|------|-------------|
| `primary_endpoint` | str | First primary outcome measure |
| `endpoint_timeframe` | str | First primary outcome timeframe |

### Eligibility

| Column | Type | Description |
|--------|------|-------------|
| `min_age` | str | Minimum age string (e.g. "18 Years") |
| `max_age` | str | Maximum age string |
| `min_age_years` | float / NaN | Numeric minimum age |
| `max_age_years` | float / NaN | Numeric maximum age |
| `sex` | str | ALL / MALE / FEMALE |
| `is_pediatric` | bool | True if min or max age < 18 years |

### Regulatory

| Column | Type | Description |
|--------|------|-------------|
| `is_fda_regulated_drug` | bool / None | FDA-regulated drug |
| `has_dmc` | bool / None | Data safety monitoring committee declared |

### Collaborators and classification

| Column | Type | Description |
|--------|------|-------------|
| `collaborators_str` | str | Semicolon-separated collaborating institutions |
| `is_biosimilar` | bool | Trial involves a biosimilar product |

## Mechanism × phase matrix (`trials_by_mechanism.csv`)

Cross-tab with mechanisms as rows, phases as columns, trial counts as cells, plus a `Total` column.

## Sponsor summary (`trials_by_sponsor.csv`)

| Column | Type | Description |
|--------|------|-------------|
| `sponsor_normalized` | str (index) | Canonical sponsor name |
| `trials` | int | Total trial count |
| `mechanisms` | int | Number of distinct mechanism classes pursued |
| `industry` | bool | True iff sponsor is INDUSTRY |

## Reports

### `landscape_report.pdf`

Reportlab-driven PDF. 24 sections:

1. Title page with executive summary stats (trial count, mechanisms, sponsors)
2. Full 6-panel landscape PNG
3. Mechanism × phase distribution table
4. Indication breakdown (config-driven)
5. Mechanism deep-dives with drug-pipeline tables
6. Late-stage (Phase 3) pipeline analysis
7. Upcoming readouts with time-to-readout
8. Config-driven mechanism highlight sections
9. Sponsor competitive landscape (top 20)
10. Company portfolio analysis
11. Industry vs academic split
12. Config-driven sponsor highlight sections
13. Enrollment and investment signals (cleaned enrollment)
14. Geographic landscape (top countries, region breakdown)
15. Study design (RCT rates, double-blind by phase)
16. Phase transition funnel
17. Phase 3 endpoint comparison
18. Combination therapy landscape
19. Patient population (pediatric vs adult)
20. Trial arms and comparator analysis
21. Biosimilar landscape
22. Whitespace and unmet needs
23. Regulatory signals (FDA, DSMB rates)
24. Data notes with query parameters and caveats

### `landscape_report.md`

Markdown mirror of the PDF for embedding in other documents.

### `landscape_supplementary.png`

Four-panel supplementary figure: top 15 countries, study design by phase, enrollment distribution, phase transition funnel.

## Analysis object (`analysis_object.pkl`)

Python dict:

| Key | Type | Description |
|-----|------|-------------|
| `trials_df` | DataFrame | Full compiled DataFrame (46+ columns) |
| `parameters` | dict | Query parameters used |
| `n_total` | int | Trial count |
| `n_by_mechanism` | dict | Count per mechanism |
| `n_by_phase` | dict | Count per phase |
| `n_by_sponsor` | dict | Count per sponsor |
| `n_industry` | int | Industry-sponsored count |
| `unique_mechanisms` | int | Distinct mechanism classes |
| `unique_sponsors` | int | Distinct sponsors |
| `mechanism_phase_matrix` | dict | Nested dict (mechanism → phase → count) |
| `timestamp` | str | ISO timestamp of the export |
| `n_with_geographic_data` | int | Trials with country info |
| `n_by_design` | dict | Count per study-design category |
| `n_combination` | int | Combination-therapy trials |
| `n_pediatric` | int | Pediatric trials |
| `n_biosimilar` | int | Biosimilar trials |
| `enrollment_outliers` | int | Enrollment outlier count |
