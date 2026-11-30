#!/usr/bin/env python3
"""Check the XeLaTeX deliverable and the provenance of the eight original plots.

Requires PyMuPDF and Pillow. This is structural and crop validation, not a
substitute for the visual transcription audit recorded in validation/README.md.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path

import fitz
from PIL import Image, ImageChops


ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source-pdf", type=Path, default=ROOT / "reference/original.pdf",
        help="Original PDF to compare (default: bundled tex/reference/original.pdf)",
    )
    args = parser.parse_args()
    manifest = json.loads((ROOT / "reference/manifest.json").read_text(encoding="utf-8"))
    source_path = args.source_pdf
    output_path = ROOT / "output/facts-on-optic-flow.pdf"
    if source_path:
        assert sha256(source_path) == manifest["source_sha256"], "Reference PDF changed"
    source = fitz.open(source_path) if source_path else None
    output = fitz.open(output_path)
    assert len(output) == 8 and (source is None or len(source) == 8), "Expected the original eight pages"
    pages = []
    for index, result in enumerate(output, 1):
        original_rect = source[index - 1].rect if source is not None else fitz.Rect(manifest["media_box_bp"])
        assert abs(original_rect.width - result.rect.width) < 0.01
        assert abs(original_rect.height - result.rect.height) < 0.01
        text = result.get_text()
        assert len(text) > 1000, f"Page {index} has insufficient editable text"
        assert "\ufffd" not in text, f"Page {index} has a replacement character"
        pages.append({
            "pdf_page": index, "printed_page": 246 + index,
            "size_bp": [round(result.rect.width, 5), round(result.rect.height, 5)],
            "text_characters": len(text), "placed_images": len(result.get_image_info()),
        })
    assert [p["placed_images"] for p in pages] == [1, 0, 0, 0, 0, 4, 4, 0]

    preserved = [
        (3, "outweight"), (2, "academical"), (4, "radial per second"),
        (4, "not small (say less than one tenth)"), (6, "veridity"),
        (8, "B208:385–387"),
    ]
    for page, phrase in preserved:
        assert phrase in " ".join(output[page - 1].get_text().split()), (page, phrase)

    crops = json.loads((ROOT / "validation/figure-crops.json").read_text(encoding="utf-8"))
    figures = []
    for crop in crops:
        asset_path = ROOT / "assets" / crop["asset"]
        if source is not None:
            original_page = source[crop["page"] - 1]
            image_ref = original_page.get_images()[0][0]
            data = source.extract_image(image_ref)["image"]
            original = Image.open(io.BytesIO(data)).crop(crop["source_pixels"]).convert("L")
            asset = Image.open(asset_path).convert("L")
            assert original.size == asset.size
            assert ImageChops.difference(original, asset).getbbox() is None, crop["asset"]
        placed = output[crop["page"] - 1].get_image_info()
        expected = crop["box_bp"]
        best = min(placed, key=lambda item: sum(abs(a - b) for a, b in zip(item["bbox"], expected)))
        delta = max(abs(a - b) for a, b in zip(best["bbox"], expected))
        assert delta < 0.02, (crop["asset"], delta)
        figures.append({
            "figure": crop["figure"], "asset": crop["asset"],
            "sha256": sha256(asset_path), "different_source_pixels": 0 if source is not None else None,
            "maximum_placement_difference_bp": round(delta, 6),
        })

    log_path = ROOT / "output/build-console.txt"
    if not log_path.is_file():
        log_path = ROOT / "validation/xelatex-build.txt"
    log = log_path.read_text(encoding="utf-8")
    forbidden = ["Missing character:", "Overfull ", "LaTeX Font Warning", "Undefined control sequence"]
    assert not any(word in log for word in forbidden), "Review XeLaTeX diagnostics"
    report = {
        "source_sha256": manifest["source_sha256"], "original_pdf_compared": source is not None,
        "output_sha256": sha256(output_path),
        "engine": log.splitlines()[0], "pages": pages,
        "figures": sorted(figures, key=lambda item: item["figure"]),
        "source_wording_spot_checks": len(preserved),
        "xelatex_missing_glyphs": 0, "xelatex_overfull_boxes": 0,
        "xelatex_font_substitution_warnings": 0,
        "limitations": "Visual proofreading remains necessary; this check does not prove full text or pixel identity.",
    }
    (ROOT / "validation/checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print("PASS: 8 pages, image placement, preserved wording, clean XeLaTeX diagnostics")
    print("Original pixel comparison: " + ("8 exact source crops" if source is not None else "skipped (pass --source-pdf)"))
    print(f"PDF SHA-256: {report['output_sha256']}")


if __name__ == "__main__":
    main()
