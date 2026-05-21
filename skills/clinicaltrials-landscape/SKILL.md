---
id: "skill_71c915d91ca64bc6a59acf61ecc6280a"
name: "clinicaltrials-landscape"
display-name: "ClinicalTrials.gov Disease Landscape Scanner"
short-description: "Pull every active trial for a disease from the ClinicalTrials.gov API v2, classify by mechanism of action, and produce a competitive landscape with phase/sponsor/geography breakdowns. Use when scoping the trial landscape for a target or indication."
category: "clinical"
keywords: "clinical trials, ClinicalTrials.gov, mechanism of action, sponsor landscape, phase distribution, IBD, competitive intelligence"
version: "1.0"
last-updated: "2026-05-20"
---

# ClinicalTrials.gov Disease Landscape Scanner

Query the free ClinicalTrials.gov v2 API, classify trials by therapeutic mechanism using a YAML disease config (or generic intervention type), and turn the raw records into a competitive landscape — heatmaps, phase distributions, sponsor pipelines, and a 24-section report.

## When to Use This Skill

Use this skill when you need to:

- ✅ Map the competitive landscape across mechanisms for any disease
- ✅ Track specific mechanism classes (anti-IL-23, anti-TL1A, JAK inhibitors, …)
- ✅ Identify sponsors and their pipeline positions by phase
- ✅ Audit phase-distribution patterns for business-development diligence
- ✅ Monitor a sponsor's disease portfolio over time
- ✅ Generate a publishable PDF report on the active trial landscape

Skip this skill for:

- ❌ Deep protocol analysis of a single trial — read the registry page directly
- ❌ Efficacy or safety comparisons between drugs — use `literature-preclinical` plus published efficacy data
- ❌ Forecasting future trial starts — the API only exposes registered studies

## Quick Start

About 30 seconds end-to-end against the live API (IBD config bundled):

```python
import sys; sys.path.insert(0, ".")
from scripts.disease_config import load_disease_config, get_default_conditions
from scripts.query_clinicaltrials import query_trials
from scripts.classify_mechanisms import classify_all
from scripts.compile_trials import compile_trials
from scripts.generate_landscape_plots import generate_landscape_plots
from scripts.export_all import export_all

config = load_disease_config("ibd")
conditions = get_default_conditions(config)
raw = query_trials(conditions=conditions,
                   statuses=["RECRUITING", "ACTIVE_NOT_RECRUITING",
                              "ENROLLING_BY_INVITATION", "NOT_YET_RECRUITING"])
classified = classify_all(raw, config=config)
trials_df = compile_trials(classified, output_dir="landscape_results")
generate_landscape_plots(trials_df, output_dir="landscape_results",
                          highlight_mechanism="Anti-IL-23 (p19)",
                          config=config)
export_all(trials_df,
           parameters={"conditions": conditions,
                        "highlight_mechanism": "Anti-IL-23 (p19)"},
           output_dir="landscape_results", config=config)
```

## Installation

| Package | Version | License | Commercial use | Install command |
|---------|---------|---------|----------------|-----------------|
| pandas | ≥1.3 | BSD-3 | yes | `pip install pandas` |
| requests | ≥2.25 | Apache-2.0 | yes | `pip install requests` |
| numpy | ≥1.20 | BSD-3 | yes | `pip install numpy` |
| matplotlib | ≥3.4 | PSF | yes | `pip install matplotlib` |
| seaborn | ≥0.11 | BSD-3 | yes | `pip install seaborn` |
| plotnine | ≥0.10 | MIT | yes | `pip install plotnine` (optional) |
| plotnine-prism | ≥0.3 | MIT | yes | `pip install plotnine-prism` (optional) |
| reportlab | ≥3.6 | BSD | yes | `pip install reportlab` (optional, PDF report) |
| pyyaml | ≥5.0 | MIT | yes | `pip install pyyaml` |

```bash
pip install pandas requests numpy matplotlib seaborn pyyaml \
            plotnine plotnine-prism reportlab
```

Requires only an internet connection. No API key.

## Inputs

**Required.**

- A list of disease/condition search terms (e.g. `["Crohn's Disease", "Ulcerative Colitis"]`).

**Optional.**

- A pre-built disease config from `disease_configs/`. IBD ships with 14 curated mechanism classes. For other indications pass `config=None` and the classifier falls back to generic intervention types.
- Mechanism filter (e.g. `"Anti-IL-23 (p19)"`).
- Sponsor filter (e.g. `"Takeda"`).
- Status filter (default: all four active states).
- Phase filter (`["PHASE2", "PHASE3"]`).

## Outputs

**CSV tables.**

- `trials_all.csv` — every retrieved trial with 46+ columns (see `references/output-schema.md`).
- `trials_by_mechanism.csv` — mechanism × phase cross-tab.
- `trials_by_sponsor.csv` — sponsor summary with trial counts and mechanism diversity.
- `trials_filtered.csv` — filtered subset if a mechanism or sponsor filter was applied.

**Plots (PNG + SVG, 300 DPI).**

- `landscape_overview.png` — 6-panel: mechanism×phase heatmap, top sponsors, phase stacked bars, mechanism counts, timeline, sponsor type.
- `landscape_supplementary.png` — 4-panel: top countries, study design by phase, enrollment distribution, phase transition funnel.

**Reports.**

- `landscape_report.md` — 24-section markdown report.
- `landscape_report.pdf` — same content as a polished PDF (requires `reportlab`).

**Analysis object.**

- `analysis_object.pkl` — pickle of the full compiled DataFrame plus aggregated stats. Load with `pickle.load(open("analysis_object.pkl", "rb"))`.

## Clarification Questions

⚠️ **CRITICAL: ASK THIS FIRST.**

1. **Data source.** Run the live API (recommended, ~30 s) or use the cached IBD demo? The API is free and unauthenticated.

2. **Disease area.** IBD (pre-built 14-class taxonomy), oncology / autoimmune / rheumatology (generic intervention-type classification), or "other" — give the condition search terms.

3. **Scope (IBD only).** All IBD (Crohn's + UC + unspecified), Crohn's only, or UC only?

4. **Focus.** Any mechanism or sponsor to highlight? For IBD demo: Anti-IL-23, Anti-TL1A, or all mechanisms?

5. **Filters.** Phase restriction? Sponsor restriction? Status filter (default keeps all four active states)?

## Standard Workflow

Four steps. Each prints a verification line.

**Step 1 — load config and query.**

```python
config = load_disease_config("ibd")          # or None for generic
conditions = get_default_conditions(config) or ["Crohn's Disease", "Ulcerative Colitis"]
raw_trials = query_trials(conditions=conditions,
                          statuses=["RECRUITING", "ACTIVE_NOT_RECRUITING",
                                     "ENROLLING_BY_INVITATION", "NOT_YET_RECRUITING"])
```

Verification: `okay Retrieved N trials from ClinicalTrials.gov`.

**Step 2 — classify and compile.**

```python
classified = classify_all(raw_trials, config=config)
trials_df = compile_trials(classified, output_dir="landscape_results")
```

Verification: `okay Trial data compiled successfully!`

**Step 3 — plots.**

```python
generate_landscape_plots(trials_df, output_dir="landscape_results",
                          highlight_mechanism="Anti-IL-23 (p19)",
                          highlight_sponsor=None, config=config)
```

Verification: `okay All landscape visualizations generated successfully!`

**Step 4 — export.**

```python
export_all(trials_df, parameters={"conditions": conditions,
                                   "highlight_mechanism": "Anti-IL-23 (p19)"},
           output_dir="landscape_results", config=config)
```

Verification: `=== Export Complete ===`.

## When Scripts Fail

1. **Fix and retry** — install the missing package, re-run.
2. **Modify** — edit `disease_configs/ibd.yaml` to add mechanism classes, edit `compile_trials.py` to extend the sponsor-normalization table.
3. **Read as a reference** — adapt mechanism classification logic for a different disease.
4. **Write from scratch** — only as a last resort.

## Decision Points

- **Config vs. generic.** Use the IBD config for IBD; for anything else write a custom YAML at `disease_configs/<disease>.yaml` (the format is documented in `references/mechanisms.md`). Without a config, the classifier returns generic intervention types only.
- **Status filter.** Default is the four active states. For business-development scans, include `COMPLETED` and `TERMINATED` to see recently-stopped programs.
- **Page limit.** `max_pages=20` is plenty for ~20K trials. Lower it to 5 for quick scans.
- **Sponsor normalization.** Edit `SPONSOR_NORMALIZATION` in `compile_trials.py` to group subsidiaries under parents (e.g. Millennium → Takeda).

## Common Issues

| Symptom | Likely cause | Resolution |
|---------|--------------|------------|
| `ConnectionError` / `Timeout` | ClinicalTrials.gov reachable from your network? | Retry after 30 s; check firewall |
| HTTP 429 (too many requests) | Rate-limit | Raise `RATE_LIMIT_DELAY` in `query_clinicaltrials.py` to 3 s |
| `ModuleNotFoundError: plotnine` | Optional plotting dep | `pip install plotnine plotnine-prism` |
| 0 trials returned | Restrictive filters or wrong terms | Broaden conditions, drop the phase filter, check status list |
| Lots of "Unclassified" mechanisms | No disease config or new molecule names | Add to the YAML taxonomy or extend `classify_mechanisms.py` |
| SVG export warning | matplotlib SVG backend | Normal — PNG always succeeds |
| Sponsor variants (e.g. Janssen vs J&J) | Inconsistent registry naming | Add the variant to `SPONSOR_NORMALIZATION` |
| `ModuleNotFoundError: yaml` | pyyaml missing | `pip install pyyaml` |
| Phase distribution looks wrong | Some studies have multiple phases (e.g. PHASE2/3) | The compiler stores both in `phase_normalized`; check the raw `phases` column |
| Geography panel missing | No site countries reported | Some trials don't disclose locations until enrollment opens — expected |

## Best Practices

- Cite the query parameters in any report — the landscape is a snapshot of the API at retrieval time. The compiled DataFrame stores the timestamp.
- Spot-check 5–10 trials manually after a run to confirm the mechanism classifier behaves as expected on your indication.
- Normalize sponsor names before claiming pipeline counts (Janssen, J&J Innovative Medicine, and Pharma all map to Johnson & Johnson).
- Keep `disease_configs/*.yaml` under version control — the taxonomy is a research artefact in its own right.

## Suggested Next Steps

1. **Mechanism deep-dive** — pull preclinical and clinical-stage evidence for a single class → `literature-preclinical`.
2. **Biomarker discovery** — for the disease, look for biomarker programs and connect to omics → `lasso-biomarker-panel`.
3. **Survival / outcome analysis** — pair with patient-level survival data → `survival-analysis-clinical`.
4. **Stakeholder export** — drop `landscape_report.md` and the plots into a deck.

## Related Skills

- `literature-preclinical` — narrative literature review of a mechanism or indication.
- `lasso-biomarker-panel` — biomarker selection on response/non-response cohorts.
- `survival-analysis-clinical` — outcome analysis on trial datasets.

## References

- ClinicalTrials.gov API v2 docs: <https://clinicaltrials.gov/data-api/api>
- Local references:
  - [`references/api-parameters.md`](references/api-parameters.md) — full query parameter reference.
  - [`references/mechanisms.md`](references/mechanisms.md) — IBD mechanism taxonomy.
  - [`references/output-schema.md`](references/output-schema.md) — every column in `trials_all.csv`.
