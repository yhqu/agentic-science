# Template Catalog

JSON spec schemas for the slide kinds the builder handles, plus three
worked examples and notes on adding a new slide kind.

← Back to [SKILL.md](../SKILL.md)
Related: [Style Guide](style_guide.md)

---

## Spec Schema Overview

A deck spec is a JSON object with `title` and a non-empty `slides` array.
Every other field is optional.

```json
{
  "title": "string",
  "subtitle": "string (optional)",
  "attribution": "string (optional)",
  "accent_color": "hex string (default: D4A04A)",
  "aspect": "16:9 (default) | 4:3",
  "footer_text": "string (default: title)",
  "slides": [
    {
      "kind": "title | bullets | table | figure | stats | callout | two_column | section_break",
      "title": "string (used by most kinds)",
      "subtitle": "string (used by title and section_break)",
      "bullets": ["string"],
      "table": {
        "headers": ["string"],
        "rows": [["any"]],
        "col_widths": [1.5, 1.0, 1.5]
      },
      "figure": {
        "path": "path/to/image.png",
        "caption": "string",
        "max_width_in": 7.5
      },
      "stats": [
        {"number": "string", "label": "string"}
      ],
      "callout": {
        "text": "string"
      },
      "two_column": {
        "left_bullets": ["string"],
        "right_figure": {"path": "...", "caption": "..."}
      }
    }
  ]
}
```

Each `slide` object specifies a `kind`. Fields not relevant to that kind
are ignored.

---

## Slide Kinds

### `title`

Centered title, gold subtitle, muted attribution. Used as the first slide.
Optional fields override deck-level `title`, `subtitle`, `attribution`.

```json
{"kind": "title"}
```

### `bullets`

Title at top, up to 6 bullets below.

```json
{
  "kind": "bullets",
  "title": "Key Findings",
  "bullets": [
    "421 genes differentially expressed at FDR < 0.05",
    "Top hits cluster in MAPK and apoptosis pathways",
    "Effects are concordant with the proposed mechanism"
  ]
}
```

### `table`

Title at top, centered table below.

```json
{
  "kind": "table",
  "title": "Top Differentially Expressed Genes",
  "table": {
    "headers": ["Gene", "log2FC", "FDR"],
    "rows": [
      ["TP53", "2.31", "3.36e-06"],
      ["MYC", "1.94", "8.71e-05"]
    ],
    "col_widths": [2.0, 2.0, 2.5]
  }
}
```

### `figure`

Title at top, centered figure with italic caption below.

```json
{
  "kind": "figure",
  "title": "Volcano plot",
  "figure": {
    "path": "figures/volcano.png",
    "caption": "Red: FDR < 0.05 and |log2FC| > 1.",
    "max_width_in": 7.5
  }
}
```

### `stats`

Title at top, 2–4 stat callouts in a row.

```json
{
  "kind": "stats",
  "title": "Pipeline Summary",
  "stats": [
    {"number": "12,341", "label": "Genes analyzed"},
    {"number": "421",    "label": "Differentially expressed"},
    {"number": "0.98",   "label": "Read alignment rate"}
  ]
}
```

### `callout`

Title at top, large callout box centered below.

```json
{
  "kind": "callout",
  "title": "Conclusion",
  "callout": {
    "text": "Compound X induces apoptosis in HeLa cells via the TP53 - BAX axis."
  }
}
```

### `two_column`

Bullets on the left, figure on the right.

```json
{
  "kind": "two_column",
  "title": "Methods Pipeline",
  "two_column": {
    "left_bullets": [
      "STAR alignment to GRCh38",
      "featureCounts gene-level quantification",
      "DESeq2 Wald test, FDR cutoff 0.05"
    ],
    "right_figure": {
      "path": "figures/pipeline.png",
      "caption": "End-to-end RNA-seq workflow."
    }
  }
}
```

### `section_break`

Standalone divider between major sections of a long deck.

```json
{
  "kind": "section_break",
  "title": "Results",
  "subtitle": "Differential expression and pathway analysis"
}
```

---

## Template 1 — Scientific Results Deck

```json
{
  "title": "Differential Expression Analysis",
  "subtitle": "RNA-seq | Treated vs Control | HeLa",
  "attribution": "Generated 2026-05-20",
  "slides": [
    {"kind": "title"},
    {
      "kind": "stats",
      "title": "Pipeline at a Glance",
      "stats": [
        {"number": "12,341", "label": "Genes quantified"},
        {"number": "421",    "label": "Differentially expressed"},
        {"number": "98.1%",  "label": "Read alignment rate"}
      ]
    },
    {
      "kind": "two_column",
      "title": "Methods",
      "two_column": {
        "left_bullets": [
          "Aligner: STAR 2.7.10b",
          "Quantifier: featureCounts 2.0.6",
          "DE method: DESeq2 1.42",
          "FDR cutoff: 0.05"
        ],
        "right_figure": {
          "path": "figures/pipeline.png",
          "caption": "Analysis pipeline overview."
        }
      }
    },
    {
      "kind": "table",
      "title": "Top DEGs",
      "table": {
        "headers": ["Gene", "log2FC", "FDR"],
        "rows": [
          ["TP53", "2.31", "3.36e-06"],
          ["MYC",  "1.94", "8.71e-05"],
          ["BAX",  "1.62", "4.10e-04"],
          ["BCL2", "-1.81", "5.20e-04"]
        ],
        "col_widths": [2.5, 2.0, 2.5]
      }
    },
    {
      "kind": "figure",
      "title": "Volcano Plot",
      "figure": {
        "path": "figures/volcano.png",
        "caption": "Top 10 genes by significance labeled. Red: FDR < 0.05 and |log2FC| > 1."
      }
    },
    {
      "kind": "callout",
      "title": "Interpretation",
      "callout": {
        "text": "Apoptotic markers BAX (up) and BCL2 (down) indicate compound X induces programmed cell death via the TP53 axis."
      }
    },
    {
      "kind": "bullets",
      "title": "Next Steps",
      "bullets": [
        "Validate top 5 DEGs by qPCR",
        "Run pathway enrichment on the full DEG list",
        "Compare to existing TP53-pathway perturbations"
      ]
    }
  ]
}
```

---

## Template 2 — Project Update Deck

For weekly lab meetings, project reviews, internal status reports.

```json
{
  "title": "Q2 Discovery Update",
  "subtitle": "HER2 binder design campaign",
  "attribution": "Project lead — 2026-05-20",
  "slides": [
    {"kind": "title"},
    {
      "kind": "stats",
      "title": "Progress at a Glance",
      "stats": [
        {"number": "847", "label": "Designs generated"},
        {"number": "42",  "label": "Validated binders"},
        {"number": "12",  "label": "Top candidates"}
      ]
    },
    {
      "kind": "section_break",
      "title": "Design",
      "subtitle": "From ML output to screening hits"
    },
    {
      "kind": "bullets",
      "title": "Design Workflow",
      "bullets": [
        "Seed designs from in-house diffusion model",
        "Filter by predicted ipTM > 0.85",
        "Order 96 top candidates"
      ]
    },
    {
      "kind": "section_break",
      "title": "Characterization",
      "subtitle": "Wet-lab validation results"
    },
    {
      "kind": "figure",
      "title": "Binding Yield Distribution",
      "figure": {
        "path": "figures/binding_yield.png",
        "caption": "Of 96 ordered, 42 expressed and bound HER2 by BLI."
      }
    },
    {
      "kind": "callout",
      "title": "Headline",
      "callout": {
        "text": "Top candidate binds HER2 at KD = 2.4e-09 M — competitive with trastuzumab."
      }
    },
    {
      "kind": "bullets",
      "title": "Next Quarter",
      "bullets": [
        "Run affinity maturation on top 3 candidates",
        "Begin Fc engineering for downstream development",
        "Establish in-vivo efficacy timeline"
      ]
    }
  ]
}
```

---

## Template 3 — Conference Talk

20-minute scientific talk: motivation, results, implications.

```json
{
  "title": "Targeting HER2 Resistance in Late-Line Breast Cancer",
  "subtitle": "Conference 2026 — Session 4B",
  "attribution": "Presenting Author — 2026-05-20",
  "slides": [
    {"kind": "title"},
    {
      "kind": "bullets",
      "title": "The Problem",
      "bullets": [
        "Trastuzumab and T-DXd extend life, but resistance emerges in 12–24 months",
        "Few options remain after T-DXd failure",
        "We hypothesized that bispecific formats can address the resistance mechanism"
      ]
    },
    {
      "kind": "figure",
      "title": "Mechanism Hypothesis",
      "figure": {
        "path": "figures/mechanism.png",
        "caption": "Proposed bispecific bridging HER2 and CD3 to recruit T cells."
      }
    },
    {
      "kind": "section_break",
      "title": "Results",
      "subtitle": "In-vitro and in-vivo evidence"
    },
    {
      "kind": "stats",
      "title": "Key Numbers",
      "stats": [
        {"number": "2.4e-09 M", "label": "HER2 KD"},
        {"number": "EC50 = 8 pM", "label": "Cell killing"},
        {"number": "84%", "label": "Tumor reduction at day 21"}
      ]
    },
    {
      "kind": "figure",
      "title": "In-vivo Efficacy",
      "figure": {
        "path": "figures/in_vivo.png",
        "caption": "Tumor volume over time in HER2+ xenografts."
      }
    },
    {
      "kind": "callout",
      "title": "Implication",
      "callout": {
        "text": "Bispecific format restores responsiveness in models resistant to all approved HER2 therapies."
      }
    },
    {
      "kind": "bullets",
      "title": "Acknowledgments",
      "bullets": [
        "Collaborators at Institution A",
        "Funding: NIH R01-XYZ",
        "Patient samples from biobank B"
      ]
    }
  ]
}
```

---

## Adding a New Slide Kind

To add a kind not covered above (say, "two-figure side-by-side"):

1. **Define the layout grid.** Decide x/y/w/h for each shape — keep within
   the 0.5-inch safe margin.
2. **Add a `_render_<kind>` helper to `scripts/build_deck.py`.** Use the
   chrome helpers (background, top rule, title, footer) and add the new
   shape arrangement.
3. **Document the schema here.** Show a minimal example and any
   non-standard options.
4. **Add a sanity-check** in `scripts/validate_output.py` if the kind has
   specific structural requirements (e.g., two images embedded).

The builder dispatches on `kind`, so no other plumbing changes.

---

## Spec Validation Rules

The builder rejects specs that fail these:

- `title` is non-empty
- `slides` is a non-empty array
- Every slide has a `kind` from the documented list
- `figure.path` files exist on disk
- `table` rows match `headers` length
- `stats` arrays contain 2–4 items
- `accent_color` is a 6-char hex string
- `aspect` is `"16:9"` or `"4:3"`

Validation failures are raised before any file is written.

---

Last updated: 2026-05-20.
