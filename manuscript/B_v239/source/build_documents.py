from pathlib import Path
import re, sys
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT,WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.style import WD_STYLE_TYPE
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
DEST=ROOT/'documents';DEST.mkdir(exist_ok=True)
def apply_font(style, sz=None):
    style.font.name='Times New Roman'
    style.font.color.rgb=RGBColor.from_string('000000')
    if sz:style.font.size=Pt(sz)
    rp=style.element.get_or_add_rPr()
    fonts=rp.find(qn('w:rFonts'))
    if fonts is not None:
        for k in ('asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme'):fonts.attrib.pop(qn('w:'+k),None)
        for k in ('ascii','hAnsi','eastAsia','cs'):fonts.set(qn('w:'+k),'Times New Roman')
def setup(doc, footer):
    sec=doc.sections[0]
    sec.page_width=Inches(8.5);sec.page_height=Inches(11);sec.left_margin=sec.right_margin=Inches(1);sec.top_margin=sec.bottom_margin=Inches(1); sec.footer_distance=Inches(.45)
    for s in doc.styles:
        if s.type==WD_STYLE_TYPE.PARAGRAPH: apply_font(s)
    n=doc.styles['Normal'];apply_font(n,12);n.paragraph_format.space_after=Pt(6);n.paragraph_format.line_spacing=1.1
    t=doc.styles['Title'];apply_font(t,19);t.paragraph_format.space_after=Pt(12);t.paragraph_format.keep_with_next=True
    for border in t.element.xpath('./w:pPr/w:pBdr/w:bottom'):border.set(qn('w:val'),'nil')
    for i in range(1,10):
        s=doc.styles[f'Heading {i}'];apply_font(s,15 if i==1 else 12.5);s.font.bold=True;s.paragraph_format.keep_with_next=True;s.paragraph_format.space_before=Pt(12);s.paragraph_format.space_after=Pt(6)
    if 'Figure Caption Custom' not in doc.styles:
        s=doc.styles.add_style('Figure Caption Custom',WD_STYLE_TYPE.PARAGRAPH);apply_font(s,10.5);s.paragraph_format.space_after=Pt(8);s.paragraph_format.line_spacing=1.05;s.paragraph_format.keep_together=True
    p=sec.footer.paragraphs[0];p.alignment=WD_ALIGN_PARAGRAPH.RIGHT
    r=p.add_run(footer+'   ');r.font.size=Pt(9);r.font.color.rgb=RGBColor.from_string('555555')
    field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');p._p.append(field)
    doc.core_properties.title=footer;doc.core_properties.author='';doc.core_properties.subject='Article B author-review synthesis v239'
def format_inline(p,t):
    # Bold only intentional Markdown spans, hyperlinks remain human-readable in Word
    for i,x in enumerate(re.split(r'\*\*(.*?)\*\*',t)):
        if x:
            r=p.add_run(x)
            if i%2:r.bold=True
    return p
def make_table(doc, raw,si):
    rows=[ [x.strip() for x in line.strip().strip('|').split('|')] for line in raw if not re.match(r'^\|\s*:?-{3}',line)]
    n=len(rows[0]);table=doc.add_table(rows=len(rows),cols=n);table.alignment=WD_TABLE_ALIGNMENT.CENTER;table.autofit=False;table.style='Table Grid'
    widths=[1.20,3.18,2.12] if n==3 else [6.5/n]*n
    # Source catalog uses two col; first column narrower
    if n==2: widths=[1.82,4.68]
    for col,w in zip(table.columns,widths):col.width=Inches(w)
    for i,row in enumerate(table.rows):
        trpr=row._tr.get_or_add_trPr();no=OxmlElement('w:cantSplit');trpr.append(no)
        if i==0:trpr.append(OxmlElement('w:tblHeader'))
        for j,(cell,w) in enumerate(zip(row.cells,widths)):
            cell.width=Inches(w);cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.TOP
            tcpr=cell._tc.get_or_add_tcPr()
            if i==0:
                shd=OxmlElement('w:shd');shd.set(qn('w:fill'),'DDE8ED');tcpr.append(shd)
            elif i%2==0:
                shd=OxmlElement('w:shd');shd.set(qn('w:fill'),'F5F7F8');tcpr.append(shd)
            margins=OxmlElement('w:tcMar')
            for edge,v in [('top',65),('bottom',65),('left',75),('right',75)]:
                el=OxmlElement('w:'+edge);el.set(qn('w:w'),str(v));el.set(qn('w:type'),'dxa');margins.append(el)
            tcpr.append(margins)
            p=cell.paragraphs[0];p.paragraph_format.space_after=Pt(0);p.paragraph_format.line_spacing=1.02;p.paragraph_format.keep_together=True
            format_inline(p,rows[i][j])
            for r in p.runs:
                r.font.name='Times New Roman';r.font.size=Pt(10);r.bold=(i==0 or (j==0 and r.bold))
            if i==0:p.paragraph_format.keep_with_next=True
    doc.add_paragraph().paragraph_format.space_after=Pt(1)
def build(source,filename,si=False):
    doc=Document();setup(doc,'Article B v239 – '+('Supporting Information' if si else ('Cover letter' if 'Cover_Letter' in filename else 'Manuscript')))
    lines=source.read_text().splitlines();i=0;in_refs=False
    while i<len(lines):
        x=lines[i].strip()
        if not x:i+=1;continue
        if x.startswith('|'):
            table=[]
            while i<len(lines) and lines[i].strip().startswith('|'):table.append(lines[i]);i+=1
            make_table(doc,table,si);continue
        if x.startswith('[[FIG:'):
            fid=x[len('[[FIG:'):-2]
            img=ROOT/'figures'/f'Fig{fid}.png'
            # Figure block on a single page, except supplementary which can flow if short
            if fid != '1' and fid != 'S1': doc.add_page_break()
            p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER;p.paragraph_format.space_after=Pt(6);p.paragraph_format.keep_with_next=True
            im=Image.open(img);width=min(6.5,6.25*im.width/im.height)
            p.add_run().add_picture(str(img),width=Inches(width))
            i+=1
            while i<len(lines) and not lines[i].strip():i+=1
            if i<len(lines):
                p=doc.add_paragraph(style='Figure Caption Custom');format_inline(p,lines[i].strip());i+=1
            continue
        if x.startswith('# '):doc.add_paragraph(x[2:],style='Title')
        elif x.startswith('## '):
            p=doc.add_heading(x[3:],level=1)
            in_refs=(x=='## References')
            if x.startswith('## Figure legends'):
                p.paragraph_format.page_break_before=True
                p.paragraph_format.keep_with_next=True
        elif x.startswith('### '):doc.add_heading(x[4:],level=2)
        else:
            p=doc.add_paragraph();format_inline(p,x)
            if in_refs:
                p.paragraph_format.space_after=Pt(4);p.paragraph_format.line_spacing=1.03
                for r in p.runs:r.font.size=Pt(10.5)
            if x.startswith('**Table '):p.paragraph_format.keep_with_next=True
        i+=1
    doc.save(DEST/filename)
build(ROOT/'manuscript.md','B_v239_Manuscript.docx')
build(ROOT/'SI.md','B_v239_Supporting_Information.docx',True)
build(ROOT/'cover_letter.md','B_v239_Cover_Letter.docx')
print('DOCX generated')
