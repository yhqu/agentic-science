# Regression guards — failure modes to prevent

Catalogue of failure modes observed in past runs of this skill, the rules that prevent them, and how each rule shows up in the code. The guards below are sorted into seven topical groups; the inline numbering matches the substring-matched assertions in the pipeline test suite (`tests/test_workflow_regression.py`).

---

## Group A — Visualization and figure embedding

**A1. Heatmap colourscale.** Tissue-expression heatmaps use a YlOrRd (sequential) or red-blue (diverging) colourmap. Monochrome brown/sepia palettes are non-perceptually-uniform and disguise outliers — never use them.

**A2. Disease-relevant tissue highlighting.** The expression heatmap's x-axis tick labels for disease-relevant tissues must be rendered in bold red. The mapping lives in `confidence_scoring.DISEASE_TISSUE_MAP`. Manually overriding without updating the map produces visually inconsistent figures.

**A3. Direction markers on the heatmap.** Each gene row carries a marker indicating predicted direction (`<` for inhibit, `>` for activate, or matplotlib-native symbols such as `v` / `^`). Never use Unicode triangle glyphs (`▸` `◂` `▲`) — they render as black boxes in Helvetica and equivalents, breaking the PDF visually.

**A4. Both pathway figures are mandatory.** `fig4_pathway_categories.png` and `fig7_ora_dot_plot.png` are pre-rendered even when ORA returns zero enriched pathways — the empty-state caption text is baked into the image. Embed both so figure numbering stays continuous; dropping them leaves gaps like 3 → 5 → 6 → 8 → 9.

**A5. P-value rendering.** Use plain ASCII scientific notation in tables and figures (e.g. `1.62e-07`, `2.80e-15`). Do not use Unicode `10⁻⁷` — the default PDF font lacks the superscript glyph and renders as `10■■`. The CSV `*_display` columns are pre-formatted with HTML `<super>` tags for use inside ReportLab `Paragraph` contexts.

---

## Group B — Gene-card content

**B1. Minimum of 25 cards.** Every PDF report includes at least 25 gene cards, or all HIGH-priority genes if there are fewer than 25 HIGH cards available (whichever is larger). Fewer cards is a regression because the readers expect to scan the depth, not just the top 5.

**B2. Full gene function text.** Each card's `function_text` is sourced via a fallback chain: UniProt `function` first, NCBI Gene `summary` second, Open Targets `description` third. Any card whose `function_text` contains a trailing ellipsis (`...`) signals that the upstream text was pre-truncated — `generate_report_data.py` strips that ellipsis. Reintroducing it is a regression.

**B3. Clean mouse-phenotype strings.** The `mouse_phenotypes` field is a `; `-joined string, not a raw Python `dict` rendering. Never write raw `repr()` output into the PDF.

**B4. Card depth.** Every card renders the full schema: `primary_hypothesis`, `go_biological_process`, `provenance[]` (Result / Source / Method per evidence line), `components_breakdown.{rank_driving, annotation_only}`, `delivery_strategy`, `tissue_distribution_summary`, `literature_details[]` (with citation counts + PMIDs), `clinical_trials_detail` (with phase breakdown + NCT IDs), and `links`. Thin cards that omit these fields are a regression to earlier report iterations.

**B5. External link URLs.** Each card header carries clickable links to UniProt, NCBI Gene, and Open Targets. The link templates and IDs come from `report_data["gene_cards"][i]["links"]` — do not hand-author URLs.

---

## Group C — Results section structure

**C1. Summary statistics table is a table.** The "Gene Discovery Summary" sub-section renders an actual table (total tests, genes passing discovery, Bonferroni-significant, FDR-supported, pLoF/missense counts, inhibit/activate counts, concordant counts). Inline prose summarising the same numbers is a regression.

**C2. Concordance table reads from the correct path.** Read `genebass_results.json.concordance[?(@.concordant==true)]`. The legacy path `direction_summary.concordant_genes` does not exist in the current schema and will silently return an empty table.

**C3. ORA pathway table reads from `enriched_pathways[]`.** The source is `pathways.json.gseapy.{inhibit,activate}.enriched_pathways[]`. Never fall back to `aggregated.*.pathways[]` — that path holds gene membership without statistics, so any table rendered from it shows `adj_p = 1.0` for every row.

**C4. ORA empty-result rendering.** When `enriched_pathways[]` is empty for both directions, render the exact text "No pathways reached adj p < 0.05" (or the equivalent mechanism-cluster table, clearly captioned as "non-statistical grouping"). Curated biological themes must not appear here — they belong in the Discussion with an explicit "not derived from ORA" caveat.

**C5. Landscape reference table placement.** The all-discovery-genes landscape PDF is appended to the main report via `pypdf.PdfWriter.append()`, but is *introduced* in the narrative in the Gene Discovery Summary subsection so readers see the full evidence set before any narrative interpretation. Do not bury the landscape pointer at the end.

**C6. Mechanism-of-action summary table.** Render the five-column table — `Mechanism | Inhibit genes | Activate genes | Top pathway | Drugs` — alongside the mechanism-cluster figure. The scannable table is the companion to the stacked-bar figure; figure-only is a regression.

---

## Group D — Narrative content rules

**D1. Render the introduction prose fields verbatim.** `report_data["introduction"]["background_prose"]`, `phenotype_overview`, `study_objectives`, `executive_summary_prose`, and `key_findings` are pre-computed. Do not paraphrase — paraphrasing shortens depth and drops carefully calibrated phrasing.

**D2. Render the methods prose sections verbatim.** Iterate `report_data["methods"]["prose_sections"]` and render each `{title, body}` pair verbatim. Do not collapse the 9 subsections to a single Methods paragraph.

**D3. Ranking claims cite pre-computed fields.** "Top by p-value" cites `report_data["verification"]["top_by_pvalue"]`. "Top by score" cites `executive_summary["top_5_targets"]`. Never recompute rankings in prose — manual sort orders drift away from the canonical sort.

**D4. "Novel target" is a defined label.** Drawn only from `report_data["verification"]["novel_candidates"]["entries"]`. The criteria: top-20 by genetic priority score, `n_drugs == 0` in Open Targets, and `n_publications ≤ 2` in literature. Any other gene called "novel" in the narrative is a hallucination guard violation.

**D5. Quantitative clinical claims carry inline citations.** Carrier frequency, drug phase, weight-loss percent, hazard ratio, etc. — every such claim takes an inline `[PMID:########]` that resolves to a `report_data["references"][]` entry or a gene card's `literature.top_papers[]` entry.

**D6. Curated themes flagged.** If a Discussion section uses curated pathway themes (e.g. "hypothalamic appetite regulation"), label them as "non-statistical curation" rather than ORA results.

**D7. The Cover and Executive Summary obey D3 and D4.** Hallucinated novel-target lists must not leak from Discussion into the Cover, Executive Summary, or Key Findings. Every cover-level number cites a pre-computed `report_data["executive_summary"]` field.

---

## Group E — Data integrity

**E1. CSV column names.** Use the authoritative list in `report_data["verification"]["csv_columns"]`. Drug-related columns are `n_drugs`, `max_drug_phase`, `top_drug`, `ot_drug_direction`, `known_drugs_display`. There is no `known_drugs` CSV column — referencing one triggers a `KeyError`.

**E2. Bonferroni-adjusted and Benjamini-Yekutieli q columns populated.** The Bonferroni adjusted-p column and the Benjamini-Yekutieli q-value column must always be populated from the CSV `*_display` columns, not left as dashes.

**E3. Effect-of-direction columns in Figure 3.** The Open Targets drug and genetic direction columns in the direction-concordance panel must be populated from `ot_drug_direction` / `ot_genetic_direction`, not "No data".

**E4. `report_data.json` is the canonical merge.** All section renderings read from `report_data.json` rather than cross-referencing the 6 underlying JSON files. Every fallback chain and every formatting decision is pre-resolved in the merge step.

---

## Group F — Pipeline runtime infrastructure

**F1. Prompt the user before running.** Before invoking `run_pipeline.py`, surface the annotation-mode and extended-annotation choices to the user with the estimated runtime cost. Default is full annotation + extended layers; `--no-extended-annotations` and `--core-only` are explicit speed overrides.

**F2. Skip prompt on resumed runs.** Do not re-prompt the user on `--resume-from-extract` runs — the choice was already made.

**F3. Use the tested ReportLab renderer.** `scripts/generate_report.py` is the deterministic PDF builder. Do not author ReportLab code inline. Past hand-authored PDF runs averaged 11 rebuilds per session due to data-key typos and layout errors, while the tested renderer succeeds in one pass.

**F4. Image height cap.** `generate_report.py` enforces `MAX_IMG_HEIGHT = 580pt` on every embedded figure. Do not override this; the cap leaves ~96 pt of headroom for captions and spacing on a US-Letter page.

**F5. Layering — keep domain rules in the domain skill.** Do not push domain-specific rules (gene-card schema, mechanism table, novel-candidate rules, citation rules) upstream into the general-purpose PDF skill. Those rules belong in `report_data.json` + `report_spec.json` + `generate_report.py`.

**F6. Fallback rendering.** If the tested renderer fails, render from `report_data.json` verbatim, treat `report_spec.json` as a mandatory checklist, and match section ordering exactly. Do not recompute rankings or paraphrase. Log the failure so the renderer can be fixed.

---

## Group G — Literature retrieval

**G1. Retry rate-limited literature queries.** Wrap each literature-search call in a 3-attempt retry-with-backoff loop (5 s → 15 s → 45 s). A rate-limit error is a transient API failure, not evidence that the gene has zero publications.

**G2. Never write entries for never-searched genes.** `literature.json.annotations[]` is a queries-issued record, not a placeholder for every top-N gene. Omit genes that were skipped (rate-limit + no retry, ran out of iterations, fell off the work list) — downstream resolution returns `{n_publications: 0, top_papers: [], source: "none"}` for missing entries.

**G3. `n_publications` from a tool result.** The integer must come from a tool call. Acceptable: a PubMed esearch count query separate from the paper-detail search, or `len(top_papers)` capped at `max_papers` (in which case it should be reported as `≥N`). Never assign integers based on agent priors ("MC4R is well-studied, so probably 50").

**G4. Verbatim paper metadata.** Title, journal, year, and PMID fields in `literature.json.annotations[].top_papers[]` must verbatim-copy what the paper-search tool returned. Do not replace returned journals with more "recognisable" ones — the renderer trusts these fields verbatim and cannot detect post-hoc fabrication.

**G5. Cite ranks only when retrieved by tool.** Narrative claims like "GIPR ranked #28" must be supported by an explicit query against `scores.json` that printed the rank into the run log. Citing ranks outside the displayed top-N without a retrieval step is a fabrication guard violation.

---

## Why these guards exist

Every entry above corresponds to a real failure observed in production runs of earlier versions of this skill. Most failures are subtle: a single misread JSON path renders a silently empty table; a paraphrased prose section drops a key qualifier; a hallucinated novel-target label undermines the credibility of the entire report.

The defence is structural — the canonical `report_data.json`, the tested renderer, the verbatim-render rule for prose fields, and the citation-required rule for quantitative claims jointly make most of these failure modes impossible without a deliberate code change. The guards in this document are the human-readable companion to the machine-readable contract in `report_spec.json`; both must be kept in sync.

When adding a new annotation source, a new figure, a new prose section, or a new gene-card field, add the corresponding guard here, in `report_spec.json`, and in the regression test suite simultaneously.
