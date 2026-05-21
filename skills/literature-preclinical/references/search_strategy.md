# Search Strategy — Query Construction and Backend Selection

How to phrase queries for preclinical-literature search and which backend to use when.

---

## Target-name canonicalization

The same target appears under multiple names in the literature. Before any search:

| Aspect | Example variants |
|---|---|
| Gene symbol (HGNC) | `BRCA1`, `TP53`, `PIK3CA` |
| Protein/family name | `cyclin-dependent kinase 4/6`, `PD-L1`, `programmed death-ligand 1` |
| Aliases | `CDK4/6` ~ `CDK4` ~ `cyclin-dependent kinase 4/6` |
| Class names | `EGFR inhibitor`, `KRAS G12C inhibitor` |

Best practice: try the most specific name first (e.g., `CDK4/6`). If hits are thin, broaden (e.g., `cyclin-dependent kinase inhibitor`). Record what worked.

---

## Query templates

The shipped script issues two phrasings per (target, disease):

1. `"<target> <disease> preclinical"` — explicit preclinical scope.
2. `"<target> <disease> in vitro in vivo"` — catches papers that report both.

Both are issued; results are merged and deduplicated.

For targets with strong drug-class context, additional phrasings can help:

3. `"<target inhibitor> <disease>"` — drug-class queries.
4. `"<target> mechanism <disease>"` — mechanism studies.
5. `"<target> resistance <disease>"` — resistance-context studies.

Avoid:
- Single-word queries — they over-match.
- "treatment" alone — too clinical-flavored, biases toward trial papers.
- Disease-only or target-only queries without the cross-product.

---

## Backend comparison

### Consensus API (default)

- Semantic ranking (not just keyword matching).
- Returns the abstract, DOI, journal, year, sometimes a one-line "takeaway".
- Free API tier; requires registration.
- Per-query limit: 50 results.
- Rate-limited.

Best when:
- The target has multiple synonyms and you want a semantic match.
- You want the most relevant top-50 quickly.

### PubMed E-utilities (fallback)

- Keyword matching against MeSH and free text.
- No semantic understanding — exact target name matters.
- Free; no key required for ≤ 3 requests per second.
- Higher limits per query (up to 10 000).
- More predictable, less curated.

Best when:
- Consensus is unreachable or rate-limited.
- The target name is unambiguous (e.g., a stable gene symbol).
- You want a wider net (more results to filter).

### Google Scholar (manual only)

Not scriptable reliably (anti-bot). Use as a manual sanity check, not an automated source.

---

## Date filters

Default 5-year window catches recent mechanism studies. Use a 10-year window when:

- Rare disease — low publication volume.
- Long target history — significant studies in earlier years.
- Mechanism studies (often older).

Avoid windows shorter than 3 years — too restrictive.

---

## Deduplication

Multiple queries can return the same paper. Dedupe by:

1. DOI (exact match).
2. Title (lower-case, whitespace-normalized).

Don't rely on PMID alone — Consensus doesn't always return PMIDs.

---

## Volume guidance

| Scope | Max results |
|---|---|
| Quick scan | 20 |
| Standard | 50 |
| Comprehensive scoping | 100–200 |
| Systematic review | 500+ (use a different workflow) |

For volumes beyond 200, the synthesis quality drops because keyword extraction errors compound. Consider switching to a dedicated systematic-review pipeline.

---

## What to record about the search

For every search, record in the synthesis report:

- Target and disease as queried.
- Exact query strings issued.
- Backend used.
- Date window.
- Date of search.
- Number of unique papers returned.
- Number per query.

This is the search-strategy section of any methods description.

---

## Failure modes

### Zero results

- Target name typo.
- Target name too specific (try a broader form).
- Disease name mismatch ("NSCLC" vs "non-small-cell lung cancer").
- Date window too narrow.

### Too many results

- Target or disease name too generic ("cancer", "kinase").
- Add a specifier (e.g., resistance, model, inhibitor).
- Tighten the date window.

### Mostly irrelevant results

- Common when target name is shared with another biology (HRAS in disease X but most papers are about RAS in disease Y).
- Add disambiguation: "<target> <disease> AND <organ>".
- Switch from Consensus to PubMed for stricter keyword matching.

---

## References

- McKeown S, Mir ZM. *Considerations for conducting systematic reviews: evaluating the performance of different methods for de-duplicating references.* Syst Rev 2021;10:38.
- Bramer WM, Giustini D, de Jonge GB, Holland L, Bekhuis T. *De-duplication of database search results for systematic reviews in EndNote.* J Med Libr Assoc 2016;104:240–243.
- National Library of Medicine. *PubMed E-utilities documentation.* https://www.ncbi.nlm.nih.gov/books/NBK25500/.
