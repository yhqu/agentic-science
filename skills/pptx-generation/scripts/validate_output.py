"""Reopen a generated .pptx and check structural QC.

Verifies file size, slide count, shape counts per slide, font consistency,
and embedded image DPI (when Pillow is available).

Inputs (CLI):
    --pptx PATH
Outputs:
    JSON summary. Exits 0 on pass, 1 if any check fails.

Example invocation
------------------
    python -m scripts.validate_output --pptx deck.pptx --out deck.validation.json
"""

from __future__ import annotations

import argparse
import io
import json
import os
import sys
import zipfile
from typing import Any, Dict, List

try:
    from pptx import Presentation
except ImportError:
    sys.exit("Install with: pip install python-pptx")

try:
    from PIL import Image
    _HAS_PIL = True
except ImportError:
    _HAS_PIL = False


CHECKS = {
    "min_file_size_bytes": 10_000,
    "min_slides": 2,
    "min_shapes_per_slide": 1,
    "min_image_dpi": 300,
    "expected_font": "Arial",
    "max_bullets_per_slide": 8,
}


def validate_pptx(path: str) -> Dict[str, Any]:
    failures: List[str] = []
    warnings: List[str] = []

    if not os.path.exists(path):
        return {"path": path, "passes": False,
                "failures": [f"File does not exist: {path}"], "warnings": []}

    file_size = os.path.getsize(path)
    if file_size < CHECKS["min_file_size_bytes"]:
        failures.append(
            f"File size {file_size} B < {CHECKS['min_file_size_bytes']} B"
        )

    prs = Presentation(path)
    slide_count = len(prs.slides)
    if slide_count < CHECKS["min_slides"]:
        failures.append(f"Only {slide_count} slides")

    slide_summaries: List[Dict[str, Any]] = []
    for i, slide in enumerate(prs.slides, 1):
        shapes = list(slide.shapes)
        n_shapes = len(shapes)
        if n_shapes < CHECKS["min_shapes_per_slide"]:
            failures.append(f"Slide {i} has no shapes")

        bullet_count = 0
        for shape in shapes:
            if not shape.has_text_frame:
                continue
            for para in shape.text_frame.paragraphs:
                if not para.text:
                    continue
                bullet_count += 1
                if (para.font and para.font.name
                        and para.font.name != CHECKS["expected_font"]):
                    warnings.append(
                        f"Slide {i}: font {para.font.name!r} (expected Arial)"
                    )

        if bullet_count > CHECKS["max_bullets_per_slide"]:
            warnings.append(
                f"Slide {i}: {bullet_count} text paragraphs "
                f"(> {CHECKS['max_bullets_per_slide']}); consider splitting"
            )

        slide_summaries.append(
            {"slide": i, "n_shapes": n_shapes, "n_paragraphs": bullet_count}
        )

    image_records = _scan_images(path)
    if _HAS_PIL:
        for img in image_records:
            if img["dpi"] is not None and img["dpi"] < CHECKS["min_image_dpi"]:
                warnings.append(
                    f"Image {img['name']} DPI={img['dpi']} "
                    f"< {CHECKS['min_image_dpi']}"
                )
    else:
        warnings.append("Pillow not installed — skipping image DPI check.")

    return {
        "path": path,
        "file_size_bytes": file_size,
        "slide_count": slide_count,
        "slides": slide_summaries,
        "image_count": len(image_records),
        "images": image_records,
        "passes": not failures,
        "failures": failures,
        "warnings": warnings,
        "thresholds": CHECKS,
    }


def _scan_images(pptx_path: str) -> List[Dict[str, Any]]:
    records: List[Dict[str, Any]] = []
    with zipfile.ZipFile(pptx_path) as z:
        for name in z.namelist():
            if name.startswith("ppt/media/"):
                info: Dict[str, Any] = {"name": os.path.basename(name)}
                if _HAS_PIL:
                    with z.open(name) as f:
                        try:
                            im = Image.open(io.BytesIO(f.read()))
                            info["width_px"] = im.width
                            info["height_px"] = im.height
                            dpi = im.info.get("dpi")
                            info["dpi"] = round(min(dpi)) if dpi else None
                            info["format"] = im.format
                        except Exception as e:
                            info["error"] = str(e)
                else:
                    info["dpi"] = None
                records.append(info)
    return records


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--pptx", required=True)
    p.add_argument("--out", help="Optional JSON output path")
    args = p.parse_args()
    report = validate_pptx(args.pptx)
    text = json.dumps(report, indent=2)
    if args.out:
        with open(args.out, "w") as f:
            f.write(text)
        print(f"✓ Validation report written: {args.out}")
    else:
        print(text)
    if report["passes"]:
        print(f"\n✓ Validation passed: {args.pptx}")
        return 0
    print(f"\n✗ Validation FAILED: {args.pptx}")
    for fail in report["failures"]:
        print(f"  - {fail}")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
