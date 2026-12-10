#!/usr/bin/env python3
"""ER-formatted author-review derivative of the frozen five-figure article.

No new analysis, source release, declaration certification or submission.
"""
from __future__ import annotations
import argparse
import json
import re
import hashlib
import shutil
import subprocess
import tempfile
import unicodedata
import zipfile
from pathlib import Path
import fitz
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Mm, Pt
import build_joint_repertoire_review_20261207 as previous

ROOT=Path(__file__).resolve().parents[1]
FONT="Liberation Serif"
MAIN=previous.MAIN
SI=previous.SI
CAP=previous.CAP
REFMETA="provenance/B_REFERENCE_METADATA_20261205.json"
PIN="e5fa4c7b9f85da9871398e79bc8827d5cc1f0177"

def require(condition,message):
    if not condition:
        raise ValueError(message)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def text(rel):
    return (ROOT/rel).read_text(encoding="utf-8")

def pinned(rel):
    return subprocess.check_output(["git","show",PIN+":"+rel],cwd=ROOT)

def call(*args,**kwargs):
    return subprocess.run(args,cwd=ROOT,check=True,**kwargs)

def normalize(value):
    return "".join(c for c in unicodedata.normalize("NFKD",value).casefold() if not unicodedata.combining(c))

def authors(record):
    names=record["authors"]
    reverse=lambda name: " ".join(reversed(name.split(", ",1)))
    out=[names[0]]+[reverse(name) for name in names[1:]]
    if len(out)>6:
        return ", ".join(out[:3])+", et al."
    if len(out)==1:
        return out[0]
    if len(out)==2:
        return out[0]+", and "+out[1]
    return ", ".join(out[:-1])+", and "+out[-1]

def chicago(record):
    a=authors(record)
    y=record["citation_year"]
    title=record["title"]
    journal=record["journal"]
    v=record["volume"]
    p=record["pages"]
    doi="https://doi.org/"+record["doi"]
    if journal in ("Zenodo","Royal Botanic Gardens, Kew"):
        return f'{a} {y}. *{title}*. {journal}, {v}, {p}. {doi}.'
    details=f" {v}"+(f": {p}" if p else "")
    return f'{a} {y}. “{title}.” *{journal}*{details}. {doi}.'

def derivative():
    src=text(MAIN)
    # The target guard authenticates the permitted prose revision against the
    # fixed methods/results, figures and SI. The derivative is compared to
    # the current canonical prose below.
    call("python","scripts/check_er_target_20261208.py")
    for rel in (CAP,REFMETA,*previous.FIGS,previous.CSV5):
        require((ROOT/rel).read_bytes()==pinned(rel),"frozen file changed: "+rel)
    front,refs=src.split("## References (author-review format)\n\n",1)
    # Strip the working-draft banner only in the derivative. Retain title page
    # placeholders; no claim of author approval or of a completed declaration.
    require(front.startswith("> **8 December 2026"),"review banner")
    front=front.split("\n\n",1)[1]
    records=json.loads(text(REFMETA))["records"]
    old_ref_lines=[l for l in refs.splitlines() if l.startswith("- ")]
    old_dois=[re.search(r"https://doi.org/(\S+)",l).group(1) for l in old_ref_lines]
    require(len(old_dois)==22 and len(set(old_dois))==22,"original bibliography")
    require(set(old_dois)=={r["doi"] for r in records},"bibliography metadata match")
    # Keep the journal's comma-before-year example; shorten multi-author
    # citations to first author et al., use "and" for exactly two authors.
    edits={}
    for r in records:
        original=r["citation"]+", "+r["citation_year"]
        last=[n.split(", ",1)[0] for n in r["authors"]]
        short=last[0] if len(last)==1 else (" and ".join(last) if len(last)==2 else last[0]+" et al.")
        new=short+", "+r["citation_year"]
        if original!=new:
            require(original not in edits or edits[original]==new,"citation ambiguity")
            edits[original]=new
    count=0
    for old,new in edits.items():
        count+=front.count(old)
        front=front.replace(old,new)
    # The short figure-index paragraph belongs to the source archive. In its
    # place include all five existing legends after References, as ER requires.
    i=front.index("## Figure legends\n")
    j=front.index("## Acknowledgments and funding",i)
    removed_index=front[i:j]
    front=front[:i]+front[j:]
    ordered=sorted(records,key=lambda r:(normalize(r["authors"][0]),r["citation_year"]))
    bibliography="\n\n".join(chicago(r) for r in ordered)
    legends=[]
    for heading,body in re.findall(r"^## (Figure [1-5]\.[^\n]+)\n(.*?)(?=^## |\Z)",text(CAP),flags=re.M|re.S):
        # Strip only file-navigation prefix, not any data, inference or limits.
        body=body.strip()
        body=re.sub(r"^\[SVG\]\([^)]+\)(?: \| \[exact reported-precision input\]\([^)]+\))?\. *","",body)
        legends.append("**"+heading+".** "+body)
    require(len(legends)==5,"figure legend count")
    result=front.rstrip()+"\n\n## References\n\n"+bibliography+"\n\n## Figure legends\n\n"+"\n\n".join(legends)+"\n"
    require(len(set(re.findall(r"https://doi.org/([^\s]+?)(?=\.\s|$)",bibliography)))==22,"rendered reference count")
    # Exact scientific paragraph preservation after reversing only known citation
    # replacements. Compare forward transformation instead of a global numeric
    # filter; that would miss changes to words and statistical qualifiers.
    raw_science=src[src.index("## Introduction"):src.index("## Figure legends\n")]
    expected=raw_science
    for old,new in edits.items():
        expected=expected.replace(old,new)
    require(result[result.index("## Introduction"):result.index("## Acknowledgments and funding")]==expected,"scientific text not preserved")
    return result,{"bibliography_records":len(records),"citation_replacements":count,
        "scientific_body_exact_except_citations":True,"source_index_retained_in_archive":bool(removed_index),
        "captions":len(legends)}

def paragraph_format(doc):
    # Explicit formatting of main text (not a forced narrow portrait SI table).
    for style in doc.styles:
        if style.type in (1,2):
            style.font.name=FONT
            style.font.size=Pt(12)
            if style.type==1:
                style.paragraph_format.line_spacing=1.5
                style.paragraph_format.space_after=Pt(5)
    for paragraph in doc.paragraphs:
        paragraph.paragraph_format.line_spacing=1.5
        paragraph.paragraph_format.space_after=Pt(5)
        if paragraph.style.name.startswith("Heading") or paragraph.style.name=="Title":
            paragraph.paragraph_format.keep_with_next=True
        if paragraph.text.strip()=="Introduction":
            # Do not strand keywords on a nearly empty preceding page.
            paragraph.paragraph_format.page_break_before=False
    for run in doc.element.body.iter(qn("w:r")):
        rp=run.get_or_add_rPr()
        fonts=rp.find(qn("w:rFonts"))
        if fonts is None:
            fonts=OxmlElement("w:rFonts");rp.insert(0,fonts)
        for k in list(fonts.attrib):
            if k.endswith("Theme"):
                del fonts.attrib[k]
        for a in ("ascii","hAnsi","eastAsia","cs"):
            fonts.set(qn("w:"+a),FONT)
        for tag in ("sz","szCs"):
            node=rp.find(qn("w:"+tag))
            if node is None:
                node=OxmlElement("w:"+tag);rp.append(node)
            node.set(qn("w:val"),"24")
    # Use the same footer on all pages, including the first and even pages.
    # The Pandoc reference template can contain a first-page or even-page
    # override, which is inappropriate for continuous submission numbering.
    doc.settings.odd_and_even_pages_header_footer=False
    for sec in doc.sections:
        sec.different_first_page_header_footer=False
        sec.page_width=Mm(210);sec.page_height=Mm(297)
        sec.top_margin=sec.bottom_margin=Mm(23)
        sec.left_margin=Mm(31);sec.right_margin=Mm(25)
        sec.footer_distance=Mm(12)
        sp=sec._sectPr
        for old in sp.findall(qn("w:lnNumType")):
            sp.remove(old)
        ln=OxmlElement("w:lnNumType")
        for key,value in {"countBy":"1","start":"1","restart":"continuous","distance":"200"}.items():
            ln.set(qn("w:"+key),value)
        sp.insert_element_before(ln,"w:pgNumType","w:cols","w:formProt","w:vAlign","w:noEndnote","w:titlePg","w:textDirection","w:bidi","w:rtlGutter","w:docGrid","w:printerSettings","w:sectPrChange")
        # Complex field syntax is supported by both Word and LibreOffice.
        # Set a clean paragraph and explicit PAGE field; do not rely on the
        # stored cached value as proof that page numbering works.
        sec.footer.is_linked_to_previous=False
        for para in list(sec.footer.paragraphs)[1:]:
            para._element.getparent().remove(para._element)
        footer=sec.footer.paragraphs[0]
        footer.clear()
        footer.alignment=WD_ALIGN_PARAGRAPH.CENTER
        footer.paragraph_format.line_spacing=1
        footer.paragraph_format.space_before=Pt(0)
        footer.paragraph_format.space_after=Pt(0)
        # LibreOffice also numbers footer lines unless explicitly suppressed.
        pr=footer._p.get_or_add_pPr()
        for old in pr.findall(qn("w:suppressLineNumbers")):
            pr.remove(old)
        pr.insert_element_before(OxmlElement("w:suppressLineNumbers"),"w:spacing","w:ind","w:contextualSpacing","w:mirrorIndents","w:suppressOverlap","w:jc","w:textDirection","w:textAlignment","w:textboxTightWrap","w:outlineLvl","w:divId","w:cnfStyle","w:rPr","w:sectPr","w:pPrChange")
        def field_char(kind):
            r=OxmlElement("w:r")
            el=OxmlElement("w:fldChar")
            el.set(qn("w:fldCharType"),kind)
            r.append(el);footer._p.append(r)
        field_char("begin")
        r=OxmlElement("w:r");el=OxmlElement("w:instrText")
        el.set(qn("xml:space"),"preserve");el.text=" PAGE "
        r.append(el);footer._p.append(r)
        field_char("separate")
        footer.add_run("1")
        field_char("end")
    doc.core_properties.author="Author review"
    doc.core_properties.last_modified_by="Author review"

def main_word(md,out,qa,work,commit):
    draft=work/"ER_main.md"
    draft.write_text(previous.links_to_pinned(md,MAIN,commit),encoding="utf-8")
    ref=work/"ref.docx";previous.reference_doc(ref,False)
    word=out/"ER_Main_Manuscript.docx"
    call("pandoc",str(draft),"--from=markdown+pipe_tables","--to=docx","--reference-doc="+str(ref),"--output="+str(word))
    doc=Document(word)
    require(not doc.tables,"unexpected main tables")
    paragraph_format(doc);doc.save(word)
    doc=Document(word)
    require(all(p.paragraph_format.line_spacing==1.5 for p in doc.paragraphs),"main line spacing")
    require(all(s._sectPr.find(qn("w:lnNumType")).get(qn("w:restart"))=="continuous" for s in doc.sections),"line numbers")
    require(all(r.find(qn("w:rPr")).find(qn("w:sz")).get(qn("w:val"))=="24" for r in doc.element.body.iter(qn("w:r"))),"main type size")
    with zipfile.ZipFile(word) as z:
        require(z.testzip() is None,"Word CRC")
        require(any(b'PAGE' in z.read(n) for n in z.namelist() if re.fullmatch(r"word/footer\d+\.xml",n)),"page number field")
    call("libreoffice","-env:UserInstallation=file://"+str(work/"lo-main"),"--headless","--convert-to","pdf","--outdir",str(out),str(word),capture_output=True)
    pdf=word.with_suffix(".pdf")
    pages=previous.raster(pdf,qa/"Main")
    # Check actual automatic line numbers in the rendered left margin.
    with fitz.open(pdf) as d:
        line_counts=[]
        footer_pages=[]
        footer_digits=[]
        keyword_page_body_chars=[]
        for page in d:
            words=page.get_text("words")
            line_counts.append(sum(w[2]<80 and w[4].isdigit() and w[1]<page.rect.height-65 for w in words))
            # Check the centered footer, not incidental digits in the line
            # number margin or the last paragraph. Keep diagnostics if it fails.
            found=[w[4] for w in words if w[1]>page.rect.height-65
                   and abs((w[0]+w[2])/2-page.rect.width/2)<60]
            digits=[w[4] for w in words if w[1]>page.rect.height-65 and w[4].isdigit()]
            footer_digits.append(digits)
            footer_pages.append(str(page.number+1) in found and digits==[str(page.number+1)])
            if "Keywords:" in page.get_text():
                keyword_page_body_chars.append(sum(len(w[4]) for w in words if w[1]<page.rect.height-65 and w[0]>80))
            print("ER_PAGE_FOOTER",page.number+1,repr(found),repr(digits),flush=True)
    (qa/"MAIN_NUMBERING_QA.json").write_text(json.dumps({"line_counts":line_counts,"footer_pages":footer_pages,"footer_digits":footer_digits,"keyword_page_body_chars":keyword_page_body_chars},indent=2)+"\n")
    require(sum(line_counts)>100 and sum(x>5 for x in line_counts)>=len(pages)//2,"rendered line numbering not observed")
    require(all(footer_pages),"rendered page numbering missing or duplicated")
    require(len(keyword_page_body_chars)==1 and keyword_page_body_chars[0]>=300,"isolated keywords page")
    return pages,line_counts

def individual_figures(out,qa,work):
    folder=out/"FIGURES";folder.mkdir()
    records=[]
    for i,rel in enumerate(previous.FIGS,1):
        raw=(ROOT/rel).read_bytes()
        # Only the visible draft kicker changes. All graph geometry, numerical
        # labels, legend text, and exact input files remain untouched.
        original=f"ARTICLE B   /   FIGURE {i}   /   AUTHOR REVIEW".encode()
        replacement=f"FIGURE {i}".encode()
        if i<5:
            require(raw.count(original)==1,"review kicker")
            rendered=raw.replace(original,replacement)
            require(rendered.replace(replacement,original,1)==raw,"non-kicker change")
        else:
            rendered=raw
        svg=work/f"Figure_{i}.svg";svg.write_bytes(rendered)
        pdf=folder/f"Figure_{i}.pdf"
        call("inkscape",str(svg),"--export-type=pdf","--export-filename="+str(pdf),capture_output=True)
        with fitz.open(pdf) as d:
            require(len(d)==1,"individual figure pages")
            pg=d[0]
            require(abs(pg.rect.width*25.4/72-180)<.2,"figure physical width")
            require("AUTHOR REVIEW" not in pg.get_text(),"draft kicker remains")
        flags=previous.raster(pdf,qa/f"Figure_{i}")
        require(not any(x["outside_text_spans"] for x in flags),"figure text outside page")
        records.append({"figure":i,"source_svg_sha256":sha(raw),"rendered_svg_sha256":sha(rendered),"pdf_sha256":sha(pdf.read_bytes()),"kicker_only":i<5})
    return records

def build(out,qa,commit):
    require(subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()==commit,"checkout pin")
    call("python","scripts/check_er_target_20261208.py")
    call("node","scripts/check_focused_review_package.mjs")
    call("node","scripts/render_joint_repertoire_figure5_20261207.mjs","--check")
    md,record=derivative()
    out.mkdir(parents=True,exist_ok=False);qa.mkdir(parents=True,exist_ok=False)
    (out/"ER_Main_Manuscript.md").write_text(md,encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="er-format-") as tmp:
        work=Path(tmp)
        main_pages,line_counts=main_word(md,out,qa,work,commit)
        si_pdf,n=previous.convert(SI,"ER_Supporting_Information",out,work,commit,True)
        si_pages=previous.raster(si_pdf,qa/"SI")
        require(n==25,"24 numerical SI tables plus editorial index")
        figs=individual_figures(out,qa,work)
    require(not any(p["outside_text_spans"] or not p["text_chars"] for p in main_pages+si_pages),"page layout flags")
    # Bundle the already verified non-identifying sensitivity source and integration receipt.
    source=out/"SOURCE";source.mkdir()
    for rel in ("evidence/B_HEAD_ISLAND_SENSITIVITY_AGGREGATE_20261209.json","provenance/B_HEAD_CODING_EDITORIAL_INTEGRATION_20261209.json"):
        dest=source/rel;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,dest)
    (out/"AUTHOR_REVIEW_ONLY.txt").write_text("Ecological Research IB2026 candidate. Main 12 point, 1.5 spacing, native continuous line numbering and automatic page numbers. Bibliography formatted from the verified 22-record ledger; full authors and prior citation sources remain in the repository. SI is separate landscape review material to preserve wide-table legibility. Five individual vector PDF figures; only editorial draft kickers removed. Author placeholders, special issue eligibility/invitation, permissions, source attribution, human page proof, final copyediting and submission approval remain open. Do not submit this package as-is.\n")
    record.update(source_commit=commit,scientific_source_pin=PIN,main_pages=len(main_pages),si_pages=len(si_pages),
        si_word_tables=n,main_rendered_line_number_counts=line_counts,main_font=FONT,main_font_points=12,
        main_line_spacing=1.5,automatic_page_numbers=True,figures=figs,
        head_coding_addendum=True,original_SI_numerical_tables_preserved=22,new_SI_tables=["S23","S24"],
        biological_refit=False,human_visual_proof=False,ready_to_submit=False)
    (qa/"FORMAT_QA.json").write_text(json.dumps(record,indent=2)+"\n")
    manifest={"audit":record,"files":{p.relative_to(out).as_posix():{"sha256":sha(p.read_bytes()),"bytes":p.stat().st_size} for p in sorted(out.rglob("*")) if p.is_file()}}
    (out/"FORMAT_MANIFEST.json").write_text(json.dumps(manifest,indent=2)+"\n")
    archive=out.parent/"ER_IB2026_FORMATTED_AUTHOR_REVIEW_ONLY.zip"
    with zipfile.ZipFile(archive,"w",compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.rglob("*")):
            if p.is_file():z.write(p,p.relative_to(out).as_posix())
    with zipfile.ZipFile(archive) as z:
        require(z.testzip() is None and set(z.namelist())==set(manifest["files"])|{"FORMAT_MANIFEST.json"},"ZIP roster/CRC")
        for p,spec in manifest["files"].items():
            require(sha(z.read(p))==spec["sha256"] and len(z.read(p))==spec["bytes"],"ZIP member mismatch")
    print("ER_FORMAT_RESULT "+json.dumps(record),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-commit",required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--qa",type=Path,required=True)
    a=p.parse_args();build(a.out.resolve(),a.qa.resolve(),a.source_commit)
