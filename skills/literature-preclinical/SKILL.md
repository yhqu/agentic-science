---
id: "skill_cc2276ede9074458ba29c29d3e45c5a7"
name: "literature-preclinical"
display-name: "Preclinical Literature Extraction"
short-description: "Search the literature for preclinical (non-clinical) studies on a target in a disease, then extract structured in vitro (cell lines, assays, findings) and in vivo (animal models, dosing, endpoints, findings) details from each abstract. Use when surveying preclinical evidence for a drug target."
category: "methodology"
keywords: "literature search, preclinical, in vitro, in vivo, xenograft, PDX, cell line, animal model, evidence synthesis, Consensus API, PubMed"
version: "1.0"
last-updated: "2026-05-20"
---

# Preclinical Literature Extraction

A focused literature workflow: given a molecular target (e.g., CDK4/6) and a disease context (e.g., triple-negative breast cancer), pull preclinical papers, parse each abstract for the experiments performed, and synthesize across papers to surface which model systems and assays appear most often.

This is narrower than a general literature review. It deliberately excludes clinical-trial papers (use a separate clinical-literature skill for those). It focuses on the evidence that informs IND-enabling decisions, target prioritization, and follow-up wet-lab planning.

---

## When to Use This Skill

✅ **Use when:**
- Surveying preclinical evidence for a drug target in a specific disease.
- Identifying which cell lines or animal models are most-used for a target.
- Cataloging in vivo endpoints (tumor volume, survival, PK, toxicity) reported across studies.
- Comparing in vitro vs. in vivo concordance — which papers report both, and do the results agree?
- Compiling a preclinical evidence landscape for an IND or grant.

❌ **Do not use when:**
- The question is about clinical trial evidence — use a clinical literature skill.
- You need automated full-text mining at scale — this is abstract-based extraction with optional manual full-text deep dive.
- You want a formal systematic review with PRISMA reporting — this is faster and less rigorous; suitable for landscape scoping, not regulatory submissions.
- You just need citation management or formatting.

---

## Quick Start

```bash
export CONSENSUS_API_KEY="your_key_here"

python scripts/preclinical_search.py \
    --target "CDK4/6" --disease "triple-negative breast cancer" \
    --max-results 50 --years 5 --output-dir out/

python scripts/extract_experiments.py \
    --input out/preclinical_search_results.csv \
    --output out/experiment_extraction.csv

python scripts/preclinical_synthesis.py \
    --search out/preclinical_search_results.csv \
    --extraction out/experiment_extraction.csv \
    --output-dir out/
```

Runtime: 1–3 minutes for the search; another 1–2 minutes for extraction. Total ~5 minutes for 50 papers.

---

## Installation

| Package | Version | License | Commercial use | Install |
|---|---|---|---|---|
| requests | ≥ 2.31 | Apache-2.0 | yes | `pip install requests` |
| pandas | ≥ 2.0 | BSD-3 | yes | `pip install pandas` |
| python-dateutil | ≥ 2.8 | Apache-2.0 / BSD | yes | `pip install python-dateutil` |
| matplotlib | ≥ 3.7 | PSF-2 | yes | `pip install matplotlib` |
| reportlab | ≥ 4.0 | BSD-3 | yes | `pip install reportlab` (optional, PDF) |

API requirements:
- **Consensus API:** requires `CONSENSUS_API_KEY` (free key at consensus.app/home/api/).
- **PubMed fallback:** no key required (used if Consensus is unreachable).

---

## Inputs

**Required:**
- `target` — molecular target name (e.g., `"CDK4/6"`, `"BRAF V600E"`, `"PD-L1"`).
- `disease` — disease or indication (e.g., `"triple-negative breast cancer"`, `"NSCLC"`).

**Optional:**
- `max_results` — papers to retrieve (default 50; Consensus per-query max is 50).
- `years` — restrict to last N years (default 5).
- `output_dir` — where artifacts go (default `preclinical_results/`).

---

## Outputs

| File | Description |
|---|---|
| `preclinical_search_results.csv` | One row per paper: source, PMID, DOI, title, authors, journal, date, abstract, URL. |
| `experiment_extraction.csv` | One row per paper: experiment type (in vitro / in vivo / both), cell lines, assays, animal models, endpoints, findings. |
| `preclinical_synthesis_report.md` | Markdown narrative synthesis with frequency tables and hyperlinks. |
| `preclinical_synthesis_report.pdf` | PDF (optional, if reportlab is installed). |
| `experiment_frequency_plots.png/svg` | Bar charts of most common cell lines, animal models, assays. |
| `analysis_object.pkl` | Pickle with the full search + extraction + synthesis state for downstream use. |

---

## Clarification Questions

### 1. ⚠️ CRITICAL: ASK THIS FIRST — Target and disease

Two facts are required and not inferable. Get them explicitly:

- **Target:** the molecular target. Note alternative names — "CDK4/6" vs "CDK4" vs "cyclin-dependent kinase 4/6". Try the most specific name first, broaden if results are thin.
- **Disease:** the indication. Note synonyms — "TNBC" vs "triple-negative breast cancer". The literature uses both.

Offer canned examples if the user is exploratory:
- a) CDK4/6 in triple-negative breast cancer.
- b) KRAS G12C in pancreatic cancer.
- c) PD-L1 in non-small-cell lung cancer.
- d) BRAF V600E in melanoma.

### 2. Search scope

- Date range: last 3, 5, or 10 years? Default 5.
- Max papers: 20 (quick scan), 50 (standard), 100 (deep scan — slower, multiple queries).

### 3. Full-text depth

Abstract-only extraction is automated. Full-text deep dive is manual:

- How many top papers to read full text? Default 30; 10 for fast; all open-access for comprehensive.

The skill points you at full-text candidates ranked by relevance; reading is the agent's job.

### 4. Output destination

Single directory for all artifacts (CSV, MD, PDF, plots, pickle).

---

## Standard Workflow

### Step 1 — Search the literature

```python
from scripts.preclinical_search import search_preclinical
results = search_preclinical(
    target="CDK4/6", disease="triple-negative breast cancer",
    max_results=50, years=5, output_dir="out/"
)
```

Backend is Consensus API (semantic ranking) by default; falls back to PubMed if Consensus is unreachable. The search runs 2–3 phrasings of the query and deduplicates by DOI and title.

Verify: `✓ Literature search completed: <N> unique papers`.

### Step 2 — Extract experiments per paper

```python
from scripts.extract_experiments import extract_all_experiments
experiments = extract_all_experiments(results, output_dir="out/")
```

Keyword-based extraction parses each abstract for:
- In vitro: cell lines, assay types (viability, proliferation, apoptosis, migration, gene expression, protein analysis, flow cytometry, reporter, signaling).
- In vivo: animal model class (xenograft, PDX, syngeneic, transgenic, metastasis), endpoints (tumor volume, survival, biomarker, imaging, histology, PK, toxicity).
- Findings keywords (direction language: "significantly inhibited", "enhanced", etc.).

Output is conservative: when the abstract doesn't contain a recognizable keyword, the field is empty rather than guessed.

### Step 3 — Synthesize across papers

```python
from scripts.preclinical_synthesis import synthesize, export
synthesis = synthesize(results, experiments, target="CDK4/6")
export(results, experiments, synthesis,
       target="CDK4/6", disease="triple-negative breast cancer",
       output_dir="out/")
```

Synthesis produces:
- Frequency table of cell lines (top N).
- Frequency table of animal models.
- In vitro vs. in vivo concordance count (papers reporting both).
- Most common assay and endpoint categories.
- Narrative paragraphs summarizing the landscape.

### Step 4 — Generate plots

```python
from scripts.generate_plots import generate_frequency_plots
generate_frequency_plots("out/experiment_extraction.csv", output_dir="out/")
```

Four-panel figure (cell lines, animal models, assays, endpoints). PNG + SVG written.

### Step 5 — Manual full-text deep dive (agent reads)

Step 5 is **agent-guided**. Use the synthesis report to pick top papers — typically those reporting both in vitro and in vivo, in high-impact journals, within the disease scope. Read full text and append per-paper findings to the `## Full-Text Insights` section of the markdown report.

This is intentionally not automated. Full-text extraction at scale is error-prone; reading 5–10 top papers yields better insight than skimming 50.

---

## When Scripts Fail

1. **Fix and retry (90%):** missing API key, package, or wrong identifier format. Install/configure and re-run.
2. **Modify scripts (5%):** keyword dictionaries can be augmented if a specific assay or cell line is missing.
3. **Use as reference (4%):** for unusual diseases (e.g., very rare conditions), adapt the search-query construction.
4. **Write from scratch (1%):** only for fundamentally different output formats.

---

## Decision Points

| Decision | Default | Override when |
|---|---|---|
| Search backend | Consensus | Fall back to PubMed if Consensus unreachable |
| Year window | 5 | 10 for rare-disease low-volume areas |
| Max results | 50 | 100 for comprehensive scoping |
| Full-text depth | 30 top papers | 10 for fast pass; all open-access for max |
| Cell line classification | Keyword dictionary | Add aliases for project-specific lines |
| Assay classification | Keyword dictionary | Add categories for niche assays |

---

## Common Issues

| Issue | Cause | Solution |
|---|---|---|
| `CONSENSUS_API_KEY not set` | Env var missing | `export CONSENSUS_API_KEY='...'`; get one at consensus.app/home/api |
| HTTP 429 (rate limit) | Too many requests | Script already retries with exponential backoff; wait and retry |
| Most papers classified as "unclassified" | Abstracts lack expected keywords | Expected for some targets; verify alternative target names |
| No results returned | Target name mismatch | Try alternative names (CDK4 vs CDK4/6 vs cyclin-dependent kinase 4) |
| Extraction misses a known cell line | Cell line not in keyword dictionary | Add to `CELL_LINE_NAMES` in `extract_experiments.py` |
| SVG export fails | `svglite` / matplotlib backend issue | Script falls back to PNG; SVG generation is best-effort |
| PDF generation skipped | `reportlab` not installed | `pip install reportlab`; Markdown is always generated |
| Authors field empty for some papers | Consensus API doesn't return authors for all sources | Acceptable; downstream synthesis doesn't depend on authors |
| Date parsing fails on some entries | Inconsistent date formats | `python-dateutil` handles most; fallback is year-only |
| Duplicates appear in results | Multiple query phrasings hit same paper | Deduplication is by DOI + title; lower-case comparison; if still duplicates, manually trim |
| Encoding errors writing CSV | Non-ASCII characters in titles | All CSV writes use `encoding="utf-8"` |
| Synthesis says "in vivo" for paper that's only in vitro | Keyword "in vivo" in abstract referring to something else | Manually correct in the extraction CSV before synthesis |

---

## Best Practices

- **Try multiple target names early.** Many targets have multiple aliases; the search backend may match differently.
- **Use date filtering wisely.** A 5-year window catches recent work; 10 years catches mechanism studies.
- **Document the search query verbatim** in the synthesis report — reviewers will ask.
- **Treat keyword extraction as a draft.** Manually verify high-stakes findings; the dictionary is heuristic.
- **Do the full-text reading.** Abstracts under-report negative results and methodological details.
- **Report query coverage and gaps.** If 30% of returned papers had no extractable in vivo experiment, say so.
- **Hyperlink everything.** DOIs and PMIDs in the synthesis report help reviewers spot-check.

---

## Suggested Next Steps

After the landscape is in hand:

1. **Read full text** of top 5–10 papers reporting both in vitro and in vivo.
2. **pathway-enrichment** if the target affects a defined pathway and you want to map it.
3. **functional-enrichment-from-degs** if RNA-seq data is available from any cited paper's GEO deposit.
4. **chip-atlas-target-genes** to identify transcription factor targets of the molecular target.
5. **Clinical literature search** (separate skill) to bridge from preclinical to clinical evidence.

---

## Related Skills

- **Companion:** [pathway-enrichment](../pathway-enrichment/SKILL.md), [data-analysis-best-practices](../data-analysis-best-practices/SKILL.md).
- **Adjacent:** clinicaltrials-landscape (for clinical evidence on the same target).

---

## References

**Bundled:**
- [references/search_strategy.md](references/search_strategy.md) — query construction, target-name canonicalization, search-backend comparison.
- [references/extraction_dictionaries.md](references/extraction_dictionaries.md) — full keyword lists for cell lines, animal models, assays, endpoints, with sources and known gaps.

**Scripts:**
- `scripts/preclinical_search.py` — Consensus + PubMed search with retry logic.
- `scripts/extract_experiments.py` — keyword-based per-paper extraction.
- `scripts/preclinical_synthesis.py` — frequency analysis and narrative synthesis.
- `scripts/generate_plots.py` — four-panel frequency plots (PNG + SVG).
- `scripts/generate_report.py` — Markdown report assembly.
- `scripts/narrative_synthesis.py` — prose generation from synthesis tables.
- `scripts/report_generation.py` — optional PDF generation via reportlab.

**External references:**
- Consensus API: https://consensus.app/home/api/.
- PubMed E-utilities: https://www.ncbi.nlm.nih.gov/books/NBK25500/.

**Primary citations:**
- Page MJ et al. *The PRISMA 2020 statement: an updated guideline for reporting systematic reviews.* BMJ 2021;372:n71.
- Kilkenny C, Browne WJ, Cuthill IC, Emerson M, Altman DG. *Improving bioscience research reporting: the ARRIVE guidelines for reporting animal research.* PLoS Biol 2010;8:e1000412.
