# PowerPoint Style Guide

The canonical layout, typography, color, and shape reference for the
.pptx output. The helpers in `scripts/build_deck.py` follow these rules
exactly.

← Back to [SKILL.md](../SKILL.md)
Related: [Template Catalog](template_catalog.md)

---

## Slide Dimensions

| Aspect | Width | Height |
|--------|-------|--------|
| 16:9 (default) | 13.333 in | 7.5 in |
| 4:3 | 10.0 in | 7.5 in |

```python
from pptx import Presentation
from pptx.util import Inches

prs = Presentation()
prs.slide_width = Inches(13.333)
prs.slide_height = Inches(7.5)
```

Even though the slides aren't physical pages, the reporting-style canon
treats them as US-Letter-equivalent: portrait would be Letter; the
landscape 16:9 is what live presentations need.

## Margins and Grid

- Outside margin: 0.5 in all four sides
- Usable content area: 12.333 × 6.5 in (16:9) or 9.0 × 6.5 in (4:3)
- Top rule: 0.5 in from top, full usable width, accent color
- Title baseline: y = 0.7 in
- Body content starts: y ≈ 1.6 in
- Footer: y = 7.05 in

Stay inside the grid. Elements outside the margin look amateurish on
projectors that crop the edges.

## Color Tokens

| Token | Hex | Use |
|-------|-----|-----|
| HEADING | `111111` | titles, section headers |
| BODY | `2C2A26` | body text, table cells |
| MUTED | `8A8378` | captions, footer, attribution |
| ACCENT | `D4A04A` | top rule, table header fill, stat callout numbers |
| ACCENT_LIGHT | `E8CC8A` | optional secondary fill |
| BG | `FFFFFF` | every slide background |
| WARM_BG | `FAF9F3` | callout box fill, alternating table rows |
| BORDER | `D5CFC5` | thin borders on callouts and table grid |
| WHITE | `FFFFFF` | table header text |
| CHART_PALETTE | `D4A04A, 0279EE, 75A025, FF9400, FD9BED, 111111` | chart series colors |

Override `ACCENT` (and `CHART_PALETTE`'s first color) to match an
organization's brand. Don't change `BG` — every slide must be white.

## Typography

Arial for everything. Sizes are intentionally generous because the deck
will be presented:

| Element | Font | Size | Weight | Color |
|---------|------|------|--------|-------|
| Title slide title | Arial | 40 pt | Bold | HEADING |
| Title slide subtitle | Arial | 18 pt | Regular | ACCENT |
| Title slide attribution | Arial | 12 pt | Regular | MUTED |
| Slide title | Arial | 32 pt | Bold | HEADING |
| Slide subtitle | Arial | 18 pt | Regular | MUTED |
| Body | Arial | 18 pt | Regular | BODY |
| Bullet | Arial | 18 pt | Regular | BODY |
| Caption | Arial | 12 pt | Italic | MUTED |
| Stat callout number | Arial | 48 pt | Bold | ACCENT |
| Stat callout label | Arial | 14 pt | Regular | MUTED |
| Table header | Arial | 12 pt | Bold | WHITE |
| Table cell | Arial | 11 pt | Regular | BODY |
| Footer | Arial | 9 pt | Regular | MUTED |

```python
FONT = "Arial"
```

`python-pptx` does not inherit `font.name` reliably — set it on **every
paragraph** you create.

## Spacing

| Element | Above | Below |
|---------|-------|-------|
| Title slide title | 1.5 in (from top) | 0.3 in |
| Title slide subtitle | 12 pt | 0.5 in |
| Slide title | 0.7 in (from top) | 0.5 in |
| Bullets first item | 0 | 8 pt |
| Bullets between items | 8 pt | 8 pt |
| Figure | 0.3 in | 0.15 in |
| Caption | 0.05 in | 0 |
| Table | 0.3 in | 0.3 in |

## Standard Slide Layout

Every content slide has:

1. White background (explicit fill)
2. Accent top rule at y = 0.5 in
3. Slide title at y = 0.7 in, x = 0.5 in, w = 12.333 in
4. Body content starting at y ≈ 1.6 in
5. Footer at y = 7.05 in showing the deck title (muted)

```python
def add_chrome(slide, slide_title, footer_text, accent_color="D4A04A"):
    from pptx.dml.color import RGBColor
    from pptx.util import Inches, Pt
    from pptx.enum.text import PP_ALIGN

    # White background
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = RGBColor(0xFF, 0xFF, 0xFF)

    # Top rule
    r, g, b = bytes.fromhex(accent_color)
    rule = slide.shapes.add_shape(
        1, Inches(0.5), Inches(0.5), Inches(12.333), Inches(0)
    )
    rule.fill.background()
    rule.line.color.rgb = RGBColor(r, g, b)
    rule.line.width = Pt(1.5)

    # Title
    title_box = slide.shapes.add_textbox(
        Inches(0.5), Inches(0.7), Inches(12.333), Inches(0.7)
    )
    p = title_box.text_frame.paragraphs[0]
    p.text = slide_title
    p.font.name = "Arial"
    p.font.size = Pt(32)
    p.font.bold = True
    p.font.color.rgb = RGBColor(0x11, 0x11, 0x11)

    # Footer
    footer_box = slide.shapes.add_textbox(
        Inches(0.5), Inches(7.05), Inches(12.333), Inches(0.4)
    )
    fp = footer_box.text_frame.paragraphs[0]
    fp.text = footer_text
    fp.font.name = "Arial"
    fp.font.size = Pt(9)
    fp.font.color.rgb = RGBColor(0x8A, 0x83, 0x78)
    fp.alignment = PP_ALIGN.RIGHT
```

## Title Slide

The title slide drops the standard chrome and uses a centered title with
optional subtitle and attribution:

```python
def title_slide(prs, title, subtitle=None, attribution=None, accent_color="D4A04A"):
    layout = prs.slide_layouts[6]      # blank
    slide = prs.slides.add_slide(layout)
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = RGBColor(0xFF, 0xFF, 0xFF)

    # Accent top rule
    r, g, b = bytes.fromhex(accent_color)
    rule = slide.shapes.add_shape(1, Inches(0.5), Inches(0.5),
                                  Inches(12.333), Inches(0))
    rule.fill.background()
    rule.line.color.rgb = RGBColor(r, g, b)
    rule.line.width = Pt(2)

    box = slide.shapes.add_textbox(Inches(1), Inches(1.8), Inches(11), Inches(3))
    tf = box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = title
    p.font.name = "Arial"
    p.font.size = Pt(40)
    p.font.bold = True
    p.font.color.rgb = RGBColor(0x11, 0x11, 0x11)

    if subtitle:
        sp = tf.add_paragraph()
        sp.text = subtitle
        sp.font.name = "Arial"
        sp.font.size = Pt(18)
        sp.font.color.rgb = RGBColor(r, g, b)
        sp.space_before = Pt(12)

    if attribution:
        attr_box = slide.shapes.add_textbox(
            Inches(0.5), Inches(7.05), Inches(12.333), Inches(0.4)
        )
        ap = attr_box.text_frame.paragraphs[0]
        ap.text = attribution
        ap.font.name = "Arial"
        ap.font.size = Pt(12)
        ap.font.color.rgb = RGBColor(0x8A, 0x83, 0x78)
```

## Bullet Slides

Bullets render with a leading `•` character via DrawingML's `buChar`.

```python
def add_bullets(slide, items, x=0.5, y=1.6, w=12.333, h=5.0, font_size=18):
    from pptx.util import Inches, Pt
    from pptx.oxml.ns import qn
    from pptx.dml.color import RGBColor

    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = box.text_frame
    tf.word_wrap = True
    for i, text in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.text = text
        p.font.name = "Arial"
        p.font.size = Pt(font_size)
        p.font.color.rgb = RGBColor(0x2C, 0x2A, 0x26)
        p.space_after = Pt(8)
        buChar = p._pPr.makeelement(qn("a:buChar"), {"char": "•"})
        p._pPr.append(buChar)
```

Keep bullets under six per slide. If you'd exceed that, split the slide
in two.

## Tables

```python
def add_styled_table(slide, headers, rows, x, y, w, h,
                     col_widths=None, accent="D4A04A"):
    from pptx.util import Inches, Pt
    from pptx.dml.color import RGBColor

    n_rows, n_cols = 1 + len(rows), len(headers)
    table_shape = slide.shapes.add_table(
        n_rows, n_cols, Inches(x), Inches(y), Inches(w), Inches(h)
    )
    table = table_shape.table

    if col_widths:
        for i, cw in enumerate(col_widths):
            table.columns[i].width = Inches(cw)

    r, g, b = bytes.fromhex(accent)
    for i, label in enumerate(headers):
        cell = table.cell(0, i)
        cell.text = label
        cell.fill.solid()
        cell.fill.fore_color.rgb = RGBColor(r, g, b)
        for p in cell.text_frame.paragraphs:
            p.font.name = "Arial"
            p.font.size = Pt(12)
            p.font.bold = True
            p.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)

    for ri, row in enumerate(rows):
        for ci, value in enumerate(row):
            cell = table.cell(ri + 1, ci)
            cell.text = str(value)
            if ri % 2 == 1:
                cell.fill.solid()
                cell.fill.fore_color.rgb = RGBColor(0xF9, 0xF7, 0xF3)
            else:
                cell.fill.background()
            for p in cell.text_frame.paragraphs:
                p.font.name = "Arial"
                p.font.size = Pt(11)
                p.font.color.rgb = RGBColor(0x2C, 0x2A, 0x26)
                if ci == 0:
                    p.font.bold = True
```

## Figures

Save figures at 300 DPI from the upstream analysis. Place centered:

```python
def add_figure(slide, image_path, caption, max_width_in=7.5,
               slide_width_in=13.333):
    from pptx.util import Inches, Pt
    from pptx.enum.text import PP_ALIGN
    from pptx.dml.color import RGBColor
    from PIL import Image

    with Image.open(image_path) as im:
        w_px, h_px = im.size
        dpi = im.info.get("dpi", (300, 300))[0]
    w_in = min(max_width_in, w_px / dpi)
    h_in = h_px / dpi * (w_in * dpi / w_px)
    x_in = (slide_width_in - w_in) / 2

    slide.shapes.add_picture(image_path, Inches(x_in), Inches(1.7),
                             width=Inches(w_in), height=Inches(h_in))

    caption_box = slide.shapes.add_textbox(
        Inches(0.5), Inches(1.7 + h_in + 0.05),
        Inches(slide_width_in - 1.0), Inches(0.4),
    )
    p = caption_box.text_frame.paragraphs[0]
    p.text = caption
    p.font.name = "Arial"
    p.font.size = Pt(12)
    p.font.italic = True
    p.font.color.rgb = RGBColor(0x8A, 0x83, 0x78)
    p.alignment = PP_ALIGN.CENTER
```

## Stat Callouts

For headline numbers:

```python
def add_stat(slide, number, label, x, y, w=3.0, h=1.5,
             accent="D4A04A"):
    from pptx.util import Inches, Pt
    from pptx.enum.text import PP_ALIGN
    from pptx.dml.color import RGBColor

    r, g, b = bytes.fromhex(accent)
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = str(number)
    p.font.name = "Arial"
    p.font.size = Pt(48)
    p.font.bold = True
    p.font.color.rgb = RGBColor(r, g, b)
    p.alignment = PP_ALIGN.CENTER

    p2 = tf.add_paragraph()
    p2.text = label
    p2.font.name = "Arial"
    p2.font.size = Pt(14)
    p2.font.color.rgb = RGBColor(0x8A, 0x83, 0x78)
    p2.alignment = PP_ALIGN.CENTER
```

Three stat callouts in a row look balanced; two work for emphasis; four
only if the labels are very short.

## Callout Boxes

```python
def add_callout(slide, text, x, y, w, h, accent="D4A04A"):
    from pptx.util import Inches, Pt
    from pptx.dml.color import RGBColor

    bg = slide.shapes.add_shape(1, Inches(x), Inches(y), Inches(w), Inches(h))
    bg.fill.solid()
    bg.fill.fore_color.rgb = RGBColor(0xFA, 0xF9, 0xF3)
    bg.line.color.rgb = RGBColor(0xD5, 0xCF, 0xC5)
    bg.line.width = Pt(0.5)

    r, g, b = bytes.fromhex(accent)
    bar = slide.shapes.add_shape(1, Inches(x), Inches(y), Inches(0.06), Inches(h))
    bar.fill.solid()
    bar.fill.fore_color.rgb = RGBColor(r, g, b)
    bar.line.fill.background()

    tx = slide.shapes.add_textbox(Inches(x + 0.2), Inches(y + 0.2),
                                  Inches(w - 0.4), Inches(h - 0.4))
    tf = tx.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = text
    p.font.name = "Arial"
    p.font.size = Pt(14)
    p.font.color.rgb = RGBColor(0x2C, 0x2A, 0x26)
```

## Numbers and Notation

- p-values, FDR: `3.36e-06` — not Unicode superscript form
- Confidence interval: `(95% CI 1.12 — 1.45)`
- Percentages: `21.4%` (no space)
- Units: `5.2 µg/mL` (non-breaking space)
- Greek: precomposed (α, β, γ)

## Validation Rules

| Check | Threshold |
|-------|-----------|
| File size | > 10 KB |
| Slide count | ≥ 2 |
| Every slide has at least 1 shape | yes |
| Every text paragraph has `font.name = "Arial"` | yes |
| Image DPI (when Pillow available) | ≥ 300 |
| Title slide has subtitle or attribution | recommended |
| Bullet slides ≤ 6 bullets | yes |

---

Last updated: 2026-05-20.
