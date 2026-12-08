#!/usr/bin/env python3
"""Build an author-review-only joint-repertoire package from committed summaries."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
from urllib.parse import quote

import fitz
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.oxml import OxmlElement
from docx.shared import Mm, Pt

ROOT = Path(__file__).resolve().parents[1]
MAIN = "manuscript/MANUSCRIPT_JOINT_REPERTOIRE_20261207.md"
SI = "manuscript/SUPPLEMENTARY_INFORMATION_JOINT_REPERTOIRE_20261207.md"
CAP = "manuscript/FIGURE_CAPTIONS_JOINT_REPERTOIRE_20261207.md"
OLD = "manuscript/SUPPLEMENTARY_INFORMATION_AUTHOR_REVIEW.md"
CSV5 = "figures/joint_repertoire_review/figure_5.csv"
FIGS = [f"figures/focused_review/figure_{i}.svg" for i in range(1, 5)] + ["figures/joint_repertoire_review/figure_5.svg"]
MOVED = {
    "Table_S11d_joint_prediction_all_panels.csv": {"rows": 120, "sha256": "d555269f572e065eeb51a5e87550da310dfb3b484d5090cb5bba015937694516"},
    "Table_S11e_external_prediction_all_panels.csv": {"rows": 30, "sha256": "ecf7e8cb2e11e7e65d02d03ed80a35326bf8d188a04c55616efff5eb5492781b"},
}

def check(ok, why):
    if not ok:
        raise ValueError(why)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def read(rel):
    return (ROOT / rel).read_text(encoding="utf-8")

def run(*args, **kw):
    return subprocess.run(args, check=True, cwd=ROOT, **kw)

def tables(text):
    return [m[0].rstrip() for m in re.finditer(r"(?:^\|[^\n]*\|\r?\n)+", text, re.M)]

def links_to_pinned(text, rel, commit):
    def replace(m):
        target = m[1]
        if re.match(r"^(https?:|mailto:|#)", target, re.I):
            return m[0]
        file, sep, anchor = target.partition("#")
        p = (ROOT / Path(rel).parent / file).resolve()
        check(p.is_relative_to(ROOT) and p.exists(), "bad relative link: " + target)
        return "](" + "https://github.com/zuizui0223/island-B/blob/" + commit + "/" + quote(p.relative_to(ROOT).as_posix(), safe="/") + (sep + anchor if sep else "") + ")"
    return re.sub(r"\]\(([^)\s]+)\)", replace, text)

def reference_doc(path, landscape):
    raw = subprocess.check_output(["pandoc", "--print-default-data-file", "reference.docx"])
    path.write_bytes(raw)
    doc = Document(path)
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.LANDSCAPE if landscape else WD_ORIENT.PORTRAIT
    sec.page_width = Mm(297 if landscape else 210)
    sec.page_height = Mm(210 if landscape else 297)
    sec.top_margin = sec.bottom_margin = Mm(19)
    sec.left_margin = sec.right_margin = Mm(19 if landscape else 24)
    for name in ("Normal", "Body Text", "First Paragraph"):
        if name in doc.styles:
            style = doc.styles[name]
            style.font.name = "Liberation Serif"
            style.font.size = Pt(11 if landscape else 12)
            style.paragraph_format.line_spacing = 1.15 if landscape else 1.7
            style.paragraph_format.space_after = Pt(5)
    for n in range(1, 7):
        name = f"Heading {n}"
        if name in doc.styles:
            doc.styles[name].font.name = "Liberation Sans"
            doc.styles[name].paragraph_format.keep_with_next = True
    doc.save(path)

def convert(rel, name, out, work, commit, landscape=False):
    src = read(rel)
    md = work / (name + ".md")
    md.write_text(links_to_pinned(src, rel, commit), encoding="utf-8")
    ref = work / (name + "-reference.docx")
    reference_doc(ref, landscape)
    word = out / (name + ".docx")
    run("pandoc", str(md), "--from=markdown+pipe_tables", "--to=docx", "--reference-doc=" + str(ref), "--output=" + str(word))
    doc = Document(word)
    doc.core_properties.author = "Author review"
    doc.core_properties.last_modified_by = "Author review"
    doc.core_properties.title = name
    for table in doc.tables:
        # Preserve all text and table rows; repeat header, prevent row splitting.
        if table.rows:
            table.rows[0]._tr.get_or_add_trPr().append(OxmlElement("w:tblHeader"))
        for row in table.rows:
            row._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
            for cell in row.cells:
                for p in cell.paragraphs:
                    p.paragraph_format.line_spacing = 1.0
                    p.paragraph_format.space_after = Pt(2)
                    for rr in p.runs:
                        rr.font.name = "Liberation Sans"
                        rr.font.size = Pt(8.5)
    check(len(doc.tables) == len(tables(src)), name + " table count")
    for actual, expected in zip(doc.tables, tables(src)):
        check(len(actual.rows) == len(expected.splitlines())-1, name + " table row count")
    doc.save(word)
    with zipfile.ZipFile(word) as z:
        check(z.testzip() is None, "Word CRC")
    run("libreoffice", "-env:UserInstallation=file://" + str(work / (name + "-lo")), "--headless", "--convert-to", "pdf", "--outdir", str(out), str(word), capture_output=True)
    pdf = out / (name + ".pdf")
    check(pdf.is_file(), name + " PDF missing")
    return pdf, len(doc.tables)

def raster(pdf, qa):
    qa.mkdir(parents=True, exist_ok=True)
    results = []
    with fitz.open(pdf) as d:
        for i, page in enumerate(d, 1):
            text = page.get_text()
            spans = [s for b in page.get_text("dict")["blocks"] if b.get("type") == 0 for l in b.get("lines", []) for s in l.get("spans", [])]
            outside = sum(1 for s in spans if not page.rect.contains(fitz.Rect(s["bbox"]) + (-0.5,-0.5,0.5,0.5)))
            page.get_pixmap(matrix=fitz.Matrix(1.5, 1.5), alpha=False).save(qa / f"page-{i:03d}.png")
            results.append({"page": i, "text_chars": len(text), "outside_text_spans": outside})
    return results

def build(out, qa, commit):
    check(re.fullmatch(r"[0-9a-f]{40}", commit) is not None, "commit pin")
    check(subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip() == commit, "checkout pin")
    # Original focused review gate is retained, not replaced.
    run("node", "scripts/check_focused_review_package.mjs")
    run("node", "scripts/render_joint_repertoire_figure5_20261207.mjs", "--check")
    old, new = tables(read(OLD)), tables(read(SI))
    check(len(old) == 21 and len(new) == 23 and old[:20] == new[:20], "original 20 SI tables")
    check(sum(len(t.splitlines())-2 for t in old[:20]) == 157, "old empirical row count")
    check([len(t.splitlines())-2 for t in new[20:22]] == [5, 4], "S21/S22 rows")
    parsed = [[x.strip() for x in row.split("|")[1:-1]] for row in new[21].splitlines()[2:]]
    with (ROOT/CSV5).open(newline="", encoding="utf-8") as f:
        check(list(csv.reader(f))[1:] == parsed, "Figure 5 exact Table S22 values")
    out.mkdir(parents=True, exist_ok=False)
    qa.mkdir(parents=True, exist_ok=False)
    source_files = [MAIN, SI, CAP, CSV5, *FIGS, "docs/JOINT_REPERTOIRE_REALLOCATION_20261207.md", "docs/SUBMISSION_TARGET_ER_IB2026_20261208.md", "submission/TARGET.json"]
    for rel in source_files:
        p = out / "SOURCE" / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / rel, p)
    # Keep the full original panel aggregates in island; this is a source
    # pointer and digest contract, not a claim of cross-repo release.
    (out/"PREDICTION_PANEL_SOURCE_RECEIPT.json").write_text(json.dumps({
        "repository": "zuizui0223/island", "parent_artifact": 15957901264,
        "parent_inner_sha256": "38dbfb3406a4968596fc6b5e70f4c1ec9dbe4383d21ea2f017cde40354185ca9",
        "prior_pollinator_artifact": 15980324772, "tables": MOVED,
        "total_slots": 150, "complete_table_bytes_in_this_package": False,
        "cross_repo_release_approved": False, "source_custody": "island",
    }, indent=2)+"\n")
    with tempfile.TemporaryDirectory(prefix="b-joint-review-") as temp:
        work = Path(temp)
        pages = {}
        doc_tables = {}
        for rel, name, landscape in ((MAIN, "Article_B_Manuscript", False), (SI, "Article_B_Supporting_Information", True), (CAP, "Article_B_Figure_Legends", False)):
            pdf, n = convert(rel, name, out, work, commit, landscape)
            doc_tables[name] = n
            pages[name] = raster(pdf, qa / name)
        proof = out / "Article_B_Five_Figures_Proof.pdf"
        run(sys.executable, "scripts/build_joint_repertoire_figure_proof_20261207.py", "--source-commit", commit, "--output", str(proof))
        pages["Five_Figures_Proof"] = raster(proof, qa / "Five_Figures_Proof")
    flags = {k: [p for p in v if p["outside_text_spans"] or not p["text_chars"]] for k,v in pages.items()}
    audit = {
        "source_commit": commit, "journal_target": "Ecological Research / IB2026", "original_si_tables_identical": 20, "original_si_rows": 157,
        "additional_summary_tables": 2, "additional_summary_rows": 9,
        "figure_count": 5, "word_table_counts": doc_tables,
        "page_counts": {k: len(v) for k,v in pages.items()}, "automated_page_flags": flags,
        "all_panel_slots_in_island": 150, "cross_repo_release_approved": False,
        "human_visual_proof": False, "new_fit": False, "ready_to_submit": False,
    }
    (qa/"PAGE_AUDIT.json").write_text(json.dumps({"audit":audit, "pages":pages},indent=2)+"\n")
    (out/"README_AUTHOR_REVIEW_ONLY.txt").write_text("Author-review only. Full source rights and reviewer access remain unresolved. Figures 1–4 retained; Figure 5 is a reported-point summary. Source panel tables remain in island. Human proof and journal format approval pending. Do not submit.\n")
    manifest = {"audit": audit, "files": {p.relative_to(out).as_posix(): {"bytes": p.stat().st_size,"sha256":sha(p.read_bytes())} for p in sorted(out.rglob("*")) if p.is_file()}}
    (out/"REVIEW_MANIFEST.json").write_text(json.dumps(manifest,indent=2)+"\n")
    archive = out.parent/"ARTICLE_B_JOINT_REPERTOIRE_AUTHOR_REVIEW_ONLY.zip"
    with zipfile.ZipFile(archive,"w",compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.rglob("*")):
            if p.is_file():
                z.write(p,p.relative_to(out).as_posix())
    with zipfile.ZipFile(archive) as z:
        check(z.testzip() is None and set(z.namelist()) == set(manifest["files"]) | {"REVIEW_MANIFEST.json"}, "archive roster")
        for name,spec in manifest["files"].items():
            raw=z.read(name)
            check(len(raw)==spec["bytes"] and sha(raw)==spec["sha256"], name)
    print("ARTICLE_B_JOINT_REVIEW_RESULT "+json.dumps(audit),flush=True)
    check(not any(flags.values()), "automated layout flags; inspect QA")

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--qa",type=Path,required=True)
    p.add_argument("--source-commit",required=True)
    a=p.parse_args()
    build(a.out.resolve(),a.qa.resolve(),a.source_commit)
