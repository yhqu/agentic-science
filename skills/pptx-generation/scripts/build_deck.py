"""Build a styled PowerPoint deck (.pptx) from a JSON spec.

Implements the style guide: 16:9 widescreen (or 4:3), Arial body, accent
top rule on every content slide, gold table headers, alternating row
shading, centered figures with italic captions, stat callouts, callout
boxes, two-column layouts, section breaks.

Inputs (CLI):
    --spec PATH
    --out PATH
Outputs:
    A .pptx file at --out.

Example invocation
------------------
    python -m scripts.build_deck --spec examples/rnaseq_deck.json --out deck.pptx
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from typing import Any, Dict, List, Optional, Sequence

try:
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.enum.text import PP_ALIGN
    from pptx.oxml.ns import qn
    from pptx.util import Inches, Pt
except ImportError:
    sys.exit("Install with: pip install python-pptx")

try:
    from PIL import Image
    _HAS_PIL = True
except ImportError:
    _HAS_PIL = False


FONT = "Arial"
HEADING = RGBColor(0x11, 0x11, 0x11)
BODY = RGBColor(0x2C, 0x2A, 0x26)
MUTED = RGBColor(0x8A, 0x83, 0x78)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
WARM_BG = RGBColor(0xFA, 0xF9, 0xF3)
BORDER = RGBColor(0xD5, 0xCF, 0xC5)
ALT_ROW = RGBColor(0xF9, 0xF7, 0xF3)

KNOWN_KINDS = {"title", "bullets", "table", "figure", "stats", "callout",
               "two_column", "section_break"}

DIMENSIONS = {
    "16:9": (13.333, 7.5),
    "4:3":  (10.0, 7.5),
}


def build_deck(
    spec: Optional[Dict[str, Any]] = None,
    spec_path: Optional[str] = None,
    output_path: str = "deck.pptx",
) -> str:
    if spec is None and spec_path is None:
        raise ValueError("Provide spec or spec_path.")
    if spec is None:
        with open(spec_path) as f:
            spec = json.load(f)
    validate_spec(spec)

    aspect = spec.get("aspect", "16:9")
    width_in, height_in = DIMENSIONS[aspect]

    prs = Presentation()
    prs.slide_width = Inches(width_in)
    prs.slide_height = Inches(height_in)

    accent = spec.get("accent_color", "D4A04A")
    footer = spec.get("footer_text") or spec["title"]

    for s in spec["slides"]:
        kind = s["kind"]
        if kind == "title":
            _render_title_slide(prs, spec, accent)
        elif kind == "section_break":
            _render_section_break(prs, s, accent, width_in)
        elif kind == "bullets":
            _render_bullets_slide(prs, s, accent, footer, width_in)
        elif kind == "table":
            _render_table_slide(prs, s, accent, footer, width_in)
        elif kind == "figure":
            _render_figure_slide(prs, s, accent, footer, width_in)
        elif kind == "stats":
            _render_stats_slide(prs, s, accent, footer, width_in)
        elif kind == "callout":
            _render_callout_slide(prs, s, accent, footer, width_in)
        elif kind == "two_column":
            _render_two_column_slide(prs, s, accent, footer, width_in)
        else:
            raise ValueError(f"Unknown slide kind {kind!r}")

    parent = os.path.dirname(os.path.abspath(output_path))
    if parent:
        os.makedirs(parent, exist_ok=True)
    prs.save(output_path)
    print(f"✓ pptx written: {output_path} "
          f"({os.path.getsize(output_path)} bytes, {len(prs.slides)} slides)")
    return output_path


def validate_spec(spec: Dict[str, Any]) -> None:
    if not isinstance(spec, dict):
        raise TypeError("Spec must be a dict.")
    if not spec.get("title"):
        raise ValueError("Spec is missing `title`.")
    slides = spec.get("slides")
    if not isinstance(slides, list) or not slides:
        raise ValueError("Spec is missing a non-empty `slides` array.")
    for i, s in enumerate(slides):
        if not isinstance(s, dict):
            raise ValueError(f"Slide {i} is not a dict.")
        kind = s.get("kind")
        if kind not in KNOWN_KINDS:
            raise ValueError(f"Slide {i} has unknown kind {kind!r}.")
        if kind == "figure":
            path = (s.get("figure") or {}).get("path")
            if not path or not os.path.exists(path):
                raise FileNotFoundError(f"Figure {path!r} not found (slide {i}).")
        if kind == "two_column":
            tc = s.get("two_column") or {}
            path = (tc.get("right_figure") or {}).get("path")
            if path and not os.path.exists(path):
                raise FileNotFoundError(
                    f"two_column figure {path!r} not found (slide {i})."
                )
        if kind == "stats":
            n = len(s.get("stats", []))
            if not 2 <= n <= 4:
                raise ValueError(
                    f"Slide {i} stats count {n} not in [2, 4]."
                )
        if kind == "table":
            t = s.get("table") or {}
            if not t.get("headers") or not isinstance(t.get("rows"), list):
                raise ValueError(f"Slide {i} table malformed.")
            ncols = len(t["headers"])
            for r in t["rows"]:
                if len(r) != ncols:
                    raise ValueError(f"Slide {i} table row length mismatch.")

    accent = spec.get("accent_color", "D4A04A")
    if not (isinstance(accent, str) and len(accent) == 6):
        raise ValueError(f"accent_color {accent!r} must be 6-char hex.")
    aspect = spec.get("aspect", "16:9")
    if aspect not in DIMENSIONS:
        raise ValueError(f"aspect must be one of {list(DIMENSIONS)}.")


# ---- chrome helpers -------------------------------------------------------


def _accent_rgb(hex_str: str) -> RGBColor:
    return RGBColor(int(hex_str[0:2], 16), int(hex_str[2:4], 16), int(hex_str[4:6], 16))


def _set_white_background(slide) -> None:
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = WHITE


def _add_top_rule(slide, accent_hex: str, width_in: float) -> None:
    rule = slide.shapes.add_shape(
        1, Inches(0.5), Inches(0.5), Inches(width_in - 1.0), Inches(0)
    )
    rule.fill.background()
    rule.line.color.rgb = _accent_rgb(accent_hex)
    rule.line.width = Pt(1.5)


def _add_title(slide, text: str, width_in: float, size_pt: int = 32) -> None:
    box = slide.shapes.add_textbox(
        Inches(0.5), Inches(0.7), Inches(width_in - 1.0), Inches(0.8)
    )
    p = box.text_frame.paragraphs[0]
    p.text = text
    p.font.name = FONT
    p.font.size = Pt(size_pt)
    p.font.bold = True
    p.font.color.rgb = HEADING


def _add_footer(slide, text: str, width_in: float) -> None:
    box = slide.shapes.add_textbox(
        Inches(0.5), Inches(7.05), Inches(width_in - 1.0), Inches(0.4)
    )
    p = box.text_frame.paragraphs[0]
    p.text = text
    p.font.name = FONT
    p.font.size = Pt(9)
    p.font.color.rgb = MUTED
    p.alignment = PP_ALIGN.RIGHT


def _add_chrome(slide, slide_title: str, footer_text: str,
                accent_hex: str, width_in: float) -> None:
    _set_white_background(slide)
    _add_top_rule(slide, accent_hex, width_in)
    _add_title(slide, slide_title, width_in)
    _add_footer(slide, footer_text, width_in)


# ---- per-kind renderers ---------------------------------------------------


def _render_title_slide(prs, spec, accent_hex):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    _set_white_background(slide)
    _add_top_rule(slide, accent_hex, prs.slide_width / 914400)

    width_in = prs.slide_width / 914400

    box = slide.shapes.add_textbox(
        Inches(1), Inches(1.8), Inches(width_in - 2.0), Inches(3)
    )
    tf = box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = spec["title"]
    p.font.name = FONT
    p.font.size = Pt(40)
    p.font.bold = True
    p.font.color.rgb = HEADING

    if spec.get("subtitle"):
        sp = tf.add_paragraph()
        sp.text = spec["subtitle"]
        sp.font.name = FONT
        sp.font.size = Pt(18)
        sp.font.color.rgb = _accent_rgb(accent_hex)
        sp.space_before = Pt(12)

    if spec.get("attribution"):
        attr_box = slide.shapes.add_textbox(
            Inches(0.5), Inches(7.05), Inches(width_in - 1.0), Inches(0.4)
        )
        ap = attr_box.text_frame.paragraphs[0]
        ap.text = spec["attribution"]
        ap.font.name = FONT
        ap.font.size = Pt(12)
        ap.font.color.rgb = MUTED


def _render_section_break(prs, s, accent_hex, width_in):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    _set_white_background(slide)
    _add_top_rule(slide, accent_hex, width_in)
    box = slide.shapes.add_textbox(
        Inches(1), Inches(2.8), Inches(width_in - 2.0), Inches(2)
    )
    tf = box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = s.get("title", "")
    p.font.name = FONT
    p.font.size = Pt(36)
    p.font.bold = True
    p.font.color.rgb = HEADING
    p.alignment = PP_ALIGN.CENTER
    if s.get("subtitle"):
        sp = tf.add_paragraph()
        sp.text = s["subtitle"]
        sp.font.name = FONT
        sp.font.size = Pt(18)
        sp.font.color.rgb = _accent_rgb(accent_hex)
        sp.alignment = PP_ALIGN.CENTER
        sp.space_before = Pt(8)


def _render_bullets_slide(prs, s, accent_hex, footer, width_in):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    _add_chrome(slide, s.get("title", ""), footer, accent_hex, width_in)
    _add_bullets(
        slide, s.get("bullets", []),
        x=0.5, y=1.7, w=width_in - 1.0, h=5.0, font_size=18,
    )


def _render_table_slide(prs, s, accent_hex, footer, width_in):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    _add_chrome(slide, s.get("title", ""), footer, accent_hex, width_in)
    t = s["table"]
    rows = t["rows"]
    n_rows = len(rows) + 1
    h = min(5.0, 0.6 + 0.4 * n_rows)
    _add_styled_table(
        slide,
        headers=t["headers"],
        rows=rows,
        x=0.5, y=1.7, w=width_in - 1.0, h=h,
        col_widths=t.get("col_widths"),
        accent_hex=accent_hex,
    )


def _render_figure_slide(prs, s, accent_hex, footer, width_in):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    _add_chrome(slide, s.get("title", ""), footer, accent_hex, width_in)
    fig = s["figure"]
    _add_figure(
        slide,
        image_path=fig["path"],
        caption=fig.get("caption", ""),
        max_width_in=fig.get("max_width_in", 7.5),
        slide_width_in=width_in,
    )


def _render_stats_slide(prs, s, accent_hex, footer, width_in):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    _add_chrome(slide, s.get("title", ""), footer, accent_hex, width_in)
    stats = s["stats"]
    box_width = 3.5
    spacing = (width_in - 1.0 - len(stats) * box_width) / max(len(stats) - 1, 1)
    y = 2.8
    for i, stat in enumerate(stats):
        x = 0.5 + i * (box_width + spacing)
        _add_stat(slide, stat["number"], stat["label"], x, y,
                  w=box_width, h=2.0, accent_hex=accent_hex)


def _render_callout_slide(prs, s, accent_hex, footer, width_in):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    _add_chrome(slide, s.get("title", ""), footer, accent_hex, width_in)
    _add_callout(
        slide,
        s["callout"]["text"],
        x=1.0, y=2.5, w=width_in - 2.0, h=3.0,
        accent_hex=accent_hex,
    )


def _render_two_column_slide(prs, s, accent_hex, footer, width_in):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    _add_chrome(slide, s.get("title", ""), footer, accent_hex, width_in)
    tc = s["two_column"]
    half = (width_in - 1.5) / 2
    _add_bullets(slide, tc.get("left_bullets", []),
                 x=0.5, y=1.7, w=half, h=5.0, font_size=16)
    if tc.get("right_figure"):
        _add_figure(
            slide,
            image_path=tc["right_figure"]["path"],
            caption=tc["right_figure"].get("caption", ""),
            max_width_in=half,
            slide_width_in=width_in,
            x_override=0.5 + half + 0.5,
            y_override=1.7,
        )


# ---- shape primitives -----------------------------------------------------


def _add_bullets(slide, items: Sequence[str], x: float, y: float,
                 w: float, h: float, font_size: int):
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = box.text_frame
    tf.word_wrap = True
    for i, text in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.text = text
        p.font.name = FONT
        p.font.size = Pt(font_size)
        p.font.color.rgb = BODY
        p.space_after = Pt(8)
        pPr = p._p.get_or_add_pPr()
        buChar = pPr.makeelement(qn("a:buChar"), {"char": "•"})
        pPr.append(buChar)


def _add_styled_table(slide, headers: Sequence[str],
                      rows: Sequence[Sequence[Any]],
                      x: float, y: float, w: float, h: float,
                      col_widths: Optional[Sequence[float]],
                      accent_hex: str):
    n_rows, n_cols = 1 + len(rows), len(headers)
    table_shape = slide.shapes.add_table(
        n_rows, n_cols, Inches(x), Inches(y), Inches(w), Inches(h)
    )
    table = table_shape.table

    if col_widths:
        for i, cw in enumerate(col_widths):
            table.columns[i].width = Inches(cw)

    accent_rgb = _accent_rgb(accent_hex)
    for i, label in enumerate(headers):
        cell = table.cell(0, i)
        cell.text = label
        cell.fill.solid()
        cell.fill.fore_color.rgb = accent_rgb
        for p in cell.text_frame.paragraphs:
            p.font.name = FONT
            p.font.size = Pt(12)
            p.font.bold = True
            p.font.color.rgb = WHITE

    for ri, row_data in enumerate(rows):
        for ci, value in enumerate(row_data):
            cell = table.cell(ri + 1, ci)
            cell.text = str(value)
            if ri % 2 == 1:
                cell.fill.solid()
                cell.fill.fore_color.rgb = ALT_ROW
            else:
                cell.fill.background()
            for p in cell.text_frame.paragraphs:
                p.font.name = FONT
                p.font.size = Pt(11)
                p.font.color.rgb = BODY
                if ci == 0:
                    p.font.bold = True


def _add_figure(slide, image_path: str, caption: str,
                max_width_in: float, slide_width_in: float,
                x_override: Optional[float] = None,
                y_override: Optional[float] = None):
    if _HAS_PIL:
        with Image.open(image_path) as im:
            w_px, h_px = im.size
            dpi_pair = im.info.get("dpi", (300, 300))
            dpi = dpi_pair[0] if isinstance(dpi_pair, tuple) else dpi_pair
        w_in = min(max_width_in, w_px / dpi)
        h_in = h_px / w_px * w_in
    else:
        w_in = max_width_in
        h_in = w_in * 0.6

    x_in = x_override if x_override is not None else (slide_width_in - w_in) / 2
    y_in = y_override if y_override is not None else 1.7

    slide.shapes.add_picture(
        image_path, Inches(x_in), Inches(y_in),
        width=Inches(w_in), height=Inches(h_in),
    )

    cap_y = y_in + h_in + 0.05
    if cap_y < 6.5:
        caption_box = slide.shapes.add_textbox(
            Inches(x_in), Inches(cap_y), Inches(w_in), Inches(0.4)
        )
        p = caption_box.text_frame.paragraphs[0]
        p.text = caption
        p.font.name = FONT
        p.font.size = Pt(12)
        p.font.italic = True
        p.font.color.rgb = MUTED
        p.alignment = PP_ALIGN.CENTER


def _add_stat(slide, number: str, label: str, x: float, y: float,
              w: float, h: float, accent_hex: str):
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = str(number)
    p.font.name = FONT
    p.font.size = Pt(48)
    p.font.bold = True
    p.font.color.rgb = _accent_rgb(accent_hex)
    p.alignment = PP_ALIGN.CENTER

    p2 = tf.add_paragraph()
    p2.text = label
    p2.font.name = FONT
    p2.font.size = Pt(14)
    p2.font.color.rgb = MUTED
    p2.alignment = PP_ALIGN.CENTER


def _add_callout(slide, text: str, x: float, y: float, w: float, h: float,
                 accent_hex: str):
    bg = slide.shapes.add_shape(1, Inches(x), Inches(y), Inches(w), Inches(h))
    bg.fill.solid()
    bg.fill.fore_color.rgb = WARM_BG
    bg.line.color.rgb = BORDER
    bg.line.width = Pt(0.5)

    accent_rgb = _accent_rgb(accent_hex)
    bar = slide.shapes.add_shape(1, Inches(x), Inches(y), Inches(0.08), Inches(h))
    bar.fill.solid()
    bar.fill.fore_color.rgb = accent_rgb
    bar.line.fill.background()

    txt = slide.shapes.add_textbox(
        Inches(x + 0.3), Inches(y + 0.2),
        Inches(w - 0.5), Inches(h - 0.4),
    )
    tf = txt.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = text
    p.font.name = FONT
    p.font.size = Pt(16)
    p.font.color.rgb = BODY


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--spec", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args()
    build_deck(spec_path=args.spec, output_path=args.out)
    print(f"\n✓ PowerPoint deck built from {args.spec} -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
