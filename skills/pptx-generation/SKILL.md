---
id: "skill_e7cd3ff6915d427081e0f642ebabe9b6"
name: "pptx-generation"
display-name: "PowerPoint Generation"
short-description: "Generate professional, scientifically-styled PowerPoint (.pptx) decks with python-pptx — title slide, bullet slides, tables, embedded figures, stat callouts, and footers — using a 16:9 widescreen layout. Use when the user explicitly asks for slides, a presentation, or a deck."
category: "reporting"
keywords: "pptx, powerpoint, python-pptx, slide deck, presentation, scientific slides, figures, tables, brand styling"
version: "1.0"
last-updated: "2026-05-20"
---

# PowerPoint Generation

Builds .pptx decks with python-pptx using a consistent 16:9 widescreen
layout: Arial throughout, accent-color top rule on every slide, gold table
headers, warm-off-white alternating rows, large stat callouts for headline
numbers, centered figures with italic captions, and a muted footer
carrying the deck title.

`scripts/build_deck.py` builds a complete deck from a JSON spec.
`scripts/validate_output.py` reopens the deck and checks structural QC.

## When to Use This Skill

✅ Use when:
- The user explicitly asks for slides, a presentation, a deck, or PowerPoint
- The output will be presented live (lab meeting, conference, board update)
- The recipient will project or screen-share the file
- The user wants editable slides they can extend with their own content

❌ Avoid when:
- The output is a written report — use docx-generation or pdf-report-generation
- The user is asking for a markdown summary in chat
- The recipient needs a long-form document with tracked changes — use docx
- The deliverable is purely tabular — a spreadsheet works better

## Quick Start

```python
from scripts.build_deck import build_deck

build_deck(
    spec_path="examples/rnaseq_deck_spec.json",
    output_path="presentation_de_analysis.pptx",
)
```

Expected runtime under 3 seconds for a 8-slide deck. Specs use the same
section/table/figure schema as docx-generation, so the same content can
render as both a document and a deck.

A minimal spec:

```json
{
  "title": "Differential Expression Analysis",
  "subtitle": "RNA-seq | Treated vs Control",
  "attribution": "Generated 2026-05-20",
  "slides": [
    {"kind": "title"},
    {"kind": "bullets",
     "title": "Key Findings",
     "bullets": ["421 genes differentially expressed at FDR < 0.05",
                 "Top hits cluster in MAPK and apoptosis pathways",
                 "Effect concordant with proposed mechanism"]},
    {"kind": "table",
     "title": "Top DEGs",
     "table": {"headers": ["Gene", "log2FC", "FDR"],
               "rows": [["TP53", "2.31", "3.36e-06"],
                        ["MYC",  "1.94", "8.71e-05"]]}},
    {"kind": "figure",
     "title": "Volcano plot",
     "figure": {"path": "figures/volcano.png",
                "caption": "Genes with FDR < 0.05 and |log2FC| > 1 highlighted."}}
  ]
}
```

## Installation

| Package | Version | License | Commercial use | Install |
|---------|---------|---------|----------------|---------|
| python-pptx | ≥ 1.0 | MIT | yes | `pip install python-pptx` |
| Pillow | ≥ 10.0 | HPND | yes | `pip install Pillow` (image dimension checks) |

```bash
pip install python-pptx Pillow
```

## Inputs

**Required**
- A deck spec — Python dict or JSON file with `title` and a non-empty
  `slides` array
- Image files referenced by `slide.figure.path`

**Optional**
- `subtitle`, `attribution` — title-slide content
- `accent_color` — hex for the top rule, table header fill, and stat
  callout numbers (default `D4A04A`)
- `aspect` — `"16:9"` (default) or `"4:3"`
- Per-slide `kind`: `title`, `bullets`, `table`, `figure`, `stats`,
  `callout`, `two_column`

**Style canon** (all reporting skills): US-Letter-equivalent 16:9 slide
(13.333 × 7.5 in), 0.5-in margins, Arial body, no Unicode superscripts
(`3.36e-06`, not 3.36 × 10⁻⁶), figures sized ≥ 80% of usable slide width,
images embedded at 300 DPI.

## Outputs

**Primary**
- A `.pptx` file at `output_path`

**Validation artifacts** (when `validate_output.py` runs)
- Structured QC summary (file size, slide count, shape counts per slide,
  image DPI, font consistency)

Downstream consumers: PowerPoint, Keynote, Google Slides, LibreOffice
Impress.

## Clarification Questions

### Q1. ⚠️ CRITICAL: ASK THIS FIRST — Is a slide deck the right format?

If the user just wants a written summary, use docx-generation or
pdf-report-generation. Decks make sense when:

- Output will be presented live or projected
- Recipient expects ~10 slides, not 10 pages
- Visual flow matters more than continuous prose

Decks are the wrong choice for grant proposals, manuscripts, or anything
that goes through tracked-changes review.

### Q2. What slides and what content?

A typical scientific deck:
1. Title slide
2. Overview / key findings (3-4 bullets or stat callouts)
3. Methods (brief)
4. Results (1 topic per slide; tables, charts, figures)
5. Discussion / interpretation
6. Next steps / conclusions

Confirm with the user which slides to include. Limit to 12 slides unless
they explicitly request more.

### Q3. Live presentation or send-as-attachment?

For live presentation, prefer large fonts (titles ≥ 32 pt, body ≥ 18 pt),
bulleted lists over paragraphs, and one idea per slide. For email
attachments, you can pack in slightly more.

### Q4. Any figures, tables, or stat callouts?

Get the source PNG paths and table data. For stat callouts (`421 genes`,
`R² = 0.98`), get the number plus a short label.

### Q5. Where should the file land?

A relative path in the current directory is fine. The script ensures the
parent directory exists.

## Standard Workflow

1. **Compose the spec** — dict or JSON file matching the schema in
   `references/template_catalog.md`
2. **Build** with `scripts/build_deck.py` — runs all styling helpers and
   writes the .pptx
3. **Validate** with `scripts/validate_output.py` — reopens, counts
   slides/shapes/images, flags font and contrast issues
4. **Optional visual check** — convert to PDF or PNG sequence with
   LibreOffice headless and skim

The build script is deterministic for the same spec (modulo any
randomized OOXML IDs PowerPoint inserts on first open).

## When Scripts Fail

1. **`KeyError` on a slide kind** — kind must be one of the supported
   types. See `references/template_catalog.md`.
2. **`FileNotFoundError` on a figure path** — image must exist before the
   build runs.
3. **Shape stacks weirdly in PowerPoint** — most often x/y/w/h causes
   overlap. The default templates lay out non-overlapping; if you
   customize positions, redo the math.
4. **Font shows as Calibri in some shapes** — python-pptx doesn't inherit
   `font.name`. The helpers set it on every paragraph; if you bypass them,
   set `paragraph.font.name = "Arial"` explicitly.
5. **Image looks blurry on a projector** — figure was saved at 72 or 100
   DPI. Re-export at 300 DPI.
6. **Top rule misaligned** — different aspect ratios change the usable
   width. The helper recomputes the rule length per slide.

## Decision Points

| Choice | Default | When to change |
|--------|---------|----------------|
| Aspect | 16:9 | 4:3 only when the venue specifies |
| Slide count | ≤ 12 | Up to 20 for tutorial-style decks |
| Title size | 36 pt | 40 pt for the title slide |
| Body bullet size | 18 pt | 16 pt if a slide has 6+ bullets (avoid that — split the slide) |
| Figure width | 7.5 in | 6 in for portraits, 11 in for ultra-wide diagrams |
| Footer | deck title | Project / version when the recipient cares |
| Stat callout count | 3 across a row | 2 for emphasis; 4 only if numbers are short |
| Accent color | `D4A04A` (gold) | Match organization brand |

## Common Issues

| Issue | Likely cause | Fix |
|-------|-------------|-----|
| File under 10 KB | Empty deck | Re-run with non-empty `slides` |
| All slides look identical | `kind` field missing or unknown | Use one of the documented kinds |
| Bullets not indented | python-pptx doesn't add buChar by default | Use the `add_bullets` helper |
| Black outline on shapes | Missing `shape.line.fill.background()` | Set it after creating every shape |
| Image off-center | Used hard-coded x | Compute `x = (slide_width - image_width) / 2` |
| Table header is grey | Cell fill not set | Apply solid fill in `add_styled_table` |
| Footer overlaps content | Body box too tall | Shrink body height; footer lives at y = 7.0 in |
| Unicode degree sign missing | Run uses Calibri | Set `paragraph.font.name = "Arial"` |
| Stat number tiny | Default 18 pt | Stat callouts need 44–48 pt |
| Validation reports 1 slide | Spec only had title kind | Add content slides |
| LibreOffice export blank | Background wasn't filled | Set `slide.background.fill.solid()` to white explicitly |
| Speaker notes lost | python-pptx writes them but Keynote doesn't always show | Verify in PowerPoint or LibreOffice |

## Best Practices

- **One idea per slide.** If a slide has 6+ bullets, split it.
- **Use the title to deliver the point.** "Treatment X reduces tumor growth by 47%" beats "Results".
- **Numbers belong in stat callouts, not body text.** A 48-pt number lands harder than the same number inside a sentence.
- **Tables top N + summary.** A 20-row table on a slide isn't legible from
  the back of the room — show the top 5 and say "see appendix for full list".
- **300 DPI figures.** Lower DPI looks fine on screen and terrible on a
  projector.
- **One accent color, used sparingly.** Gold for the top rule, table
  headers, stat callout numbers — nowhere else.

## Suggested Next Steps

- **Rehearse before presenting.** Open the deck in the actual tool you'll
  present from (PowerPoint, Keynote, Google Slides) — rendering can vary.
- **Export PDF for archival.** A PDF copy avoids font-substitution issues
  if the recipient doesn't have Arial.
- **Build the matching written report** with docx-generation when the
  audience also wants a take-home.
- **Iterate on the spec.** The JSON spec is reusable — bump version, swap a
  figure, rebuild.

## Related Skills

- **docx-generation** — same style canon for editable Word output
- **pdf-report-generation** — same style canon for final-form PDFs
- Any analysis skill that produces figures and tables

## References

### Local documentation
- [references/style_guide.md](references/style_guide.md) — slide dimensions,
  typography, color tokens, layout grid, OOXML/DrawingML snippets
- [references/template_catalog.md](references/template_catalog.md) — JSON
  schema for the deck spec, three worked examples, and instructions for
  adding a new slide kind

### Tools and tutorials
- python-pptx documentation: https://python-pptx.readthedocs.io/
- Office Open XML reference: https://www.ecma-international.org/publications/standards/Ecma-376.htm
- LibreOffice headless conversion: https://help.libreoffice.org/latest/en-US/text/shared/guide/start_parameters.html
