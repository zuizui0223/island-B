#!/usr/bin/env python3
"""Build an A4 vector proof from the four 180 mm focused SVGs and captions.

Requires Inkscape, ReportLab, pypdf and Liberation Sans. This is an editorial
export of committed aggregate graphics, not a biological analysis.
"""
from __future__ import annotations

import argparse
import hashlib
import html
import io
import json
import posixpath
import re
import subprocess
import tempfile
from pathlib import Path
from urllib.parse import quote

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import KeepTogether, Paragraph, SimpleDocTemplate, Spacer


ROOT = Path(__file__).resolve().parents[1]


def register_fonts() -> None:
    for name, query in [("Proof", "Liberation Sans"), ("ProofBold", "Liberation Sans:style=Bold")]:
        resolved = subprocess.check_output(
            ["fc-match", "-f", "%{file}", query], text=True
        ).strip()
        if not Path(resolved).is_file():
            raise RuntimeError("Liberation Sans font not resolved")
        pdfmetrics.registerFont(TTFont(name, resolved))


def caption_markup(text: str, source_commit: str) -> str:
    text = re.sub(r"^\[SVG\]\([^)]+\)\.\s*", "", text.strip())
    parts, cursor = [], 0
    for match in re.finditer(r"\[([^\]]+)\]\(([^)]+)\)", text):
        parts.append(html.escape(text[cursor:match.start()]))
        label, target = match.groups()
        if not target.startswith(("https://", "http://")):
            rel = posixpath.normpath(posixpath.join("manuscript", target))
            if rel.startswith("../"):
                raise ValueError("Caption link escapes repository")
            target = (
                "https://github.com/zuizui0223/island-B/blob/"
                + source_commit + "/" + quote(rel, safe="/")
            )
        parts.append('<link href="' + html.escape(target, quote=True)
                     + '" color="#245d69">' + html.escape(label) + "</link>")
        cursor = match.end()
    parts.append(html.escape(text[cursor:]))
    return "".join(parts).replace("\n\n", "<br/><br/>").replace("\n", " ")


def build(output: Path, source_commit: str) -> dict:
    register_fonts()
    output.parent.mkdir(parents=True, exist_ok=True)
    writer = PdfWriter()
    page_width, page_height = A4
    figure_records = []
    with tempfile.TemporaryDirectory(prefix="island-b-figure-proof-") as tmp_name:
        tmp = Path(tmp_name)
        for number in range(1, 5):
            svg = ROOT / "figures/focused_review" / f"figure_{number}.svg"
            pdf = tmp / f"figure_{number}.pdf"
            subprocess.run(
                ["inkscape", str(svg), "--export-type=pdf",
                 "--export-filename=" + str(pdf)],
                check=True, capture_output=True, text=True,
            )
            graphic = PdfReader(pdf)
            if len(graphic.pages) != 1:
                raise ValueError("Expected one vector page per SVG")
            source_page = graphic.pages[0]
            width = float(source_page.mediabox.width)
            height = float(source_page.mediabox.height)
            if abs(width / mm - 180) > 0.1 or height / mm > 275:
                raise ValueError("SVG physical dimensions exceed the proof specification")
            page = writer.add_blank_page(width=page_width, height=page_height)
            page.merge_transformed_page(
                source_page,
                Transformation().translate(
                    (page_width - width) / 2, (page_height - height) / 2
                ),
            )
            footer_buffer = io.BytesIO()
            footer = canvas.Canvas(footer_buffer, pagesize=A4, invariant=1)
            footer.setFont("Proof", 7.5)
            footer.setFillColor(colors.HexColor("#53646b"))
            footer.drawCentredString(
                page_width / 2, 5 * mm,
                f"Article B | 180 mm author-review proof | 6 December 2026 | Figure {number}/4",
            )
            footer.save()
            page.merge_page(PdfReader(footer_buffer).pages[0])
            figure_records.append({
                "figure": number, "width_mm": round(width / mm, 4),
                "height_mm": round(height / mm, 4),
                "svg_sha256": hashlib.sha256(svg.read_bytes()).hexdigest(),
            })

        captions = (ROOT / "manuscript/FOCUSED_FIGURE_CAPTIONS.md").read_text()
        blocks = re.findall(
            r"^## (Figure [1-4]\.[^\n]+)\n(.*?)(?=^## |\Z)",
            captions, flags=re.M | re.S,
        )
        if len(blocks) != 4:
            raise ValueError("Expected four figure legends")
        title_style = ParagraphStyle(
            "title", fontName="ProofBold", fontSize=18, leading=22,
            textColor=colors.HexColor("#18272d"), spaceAfter=12,
        )
        heading_style = ParagraphStyle(
            "heading", fontName="ProofBold", fontSize=11, leading=14,
            textColor=colors.HexColor("#18272d"), spaceAfter=5,
        )
        body_style = ParagraphStyle(
            "body", fontName="Proof", fontSize=9.5, leading=12.5,
            textColor=colors.HexColor("#18272d"), spaceAfter=12,
        )
        small_style = ParagraphStyle(
            "small", parent=body_style, fontSize=8.5, leading=11,
        )
        story = [
            Paragraph("Article B - figure legends and proof notes", title_style),
            Paragraph(
                "Four vector figures at 180 mm width, prepared for author review on "
                "6 December 2026. Minimum figure text is 7.37 pt. Layout and one "
                "ambiguous note were revised; numerical estimates, intervals, axis "
                "domains and deterministic ranges are preserved. This proof does "
                "not constitute author approval or journal acceptance.",
                body_style,
            ),
        ]
        for heading, body in blocks:
            story.append(KeepTogether([
                Paragraph(html.escape(heading), heading_style),
                Paragraph(caption_markup(body, source_commit), body_style),
            ]))
            story.append(Spacer(1, 3))
        story.append(Paragraph(
            "Numerical input parent: " + html.escape(source_commit)
            + ". The revised SVGs and renderer are maintained in island-B. "
            "Original failed primary comparisons, insufficient native-status support "
            "and nonestimable outcomes remain in the accompanying manuscript and SI.",
            small_style,
        ))

        caption_pdf = tmp / "captions.pdf"
        def page_footer(canv, doc):
            canv.saveState()
            canv.setFont("Proof", 7.5)
            canv.setFillColor(colors.HexColor("#53646b"))
            canv.drawCentredString(
                page_width / 2, 8 * mm,
                f"Article B | Figure legends | Proof page {doc.page + 4}",
            )
            canv.restoreState()
        SimpleDocTemplate(
            str(caption_pdf), pagesize=A4, leftMargin=16*mm, rightMargin=16*mm,
            topMargin=15*mm, bottomMargin=17*mm, title="Article B figure legends",
            author="Article B author-review working draft",
        ).build(story, onFirstPage=page_footer, onLaterPages=page_footer)
        for page in PdfReader(caption_pdf).pages:
            writer.add_page(page)
        writer.add_metadata({
            "/Title": "Article B - four figures at 180 mm with legends",
            "/Author": "Article B author-review working draft",
            "/Subject": "Frozen aggregate figures; revised layout, no new ecological fits",
            "/Keywords": "floral traits, island floras, author review, 180 mm",
        })
        with output.open("wb") as handle:
            writer.write(handle)
    final = PdfReader(output)
    return {
        "output": str(output), "pages": len(final.pages),
        "sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
        "bytes": output.stat().st_size, "figures": figure_records,
        "caption_blocks": len(blocks), "source_commit": source_commit,
        "scope": "Vector editorial export; no protected-data re-estimation.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--source-commit", default="b88d51da21d47b72a275cd2a1cef7fb5a33a1a48"
    )
    args = parser.parse_args()
    if not re.fullmatch(r"[0-9a-f]{40}", args.source_commit):
        parser.error("--source-commit must be a complete Git commit SHA")
    print(json.dumps(build(args.output.resolve(), args.source_commit), indent=2))
