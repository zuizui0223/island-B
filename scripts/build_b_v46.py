"""Build an author-review submission package; no raw data or refit."""
from pathlib import Path
import re, subprocess, os, shutil, sys, hashlib
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
root=Path(__file__).resolve().parents[1] if Path(__file__).parent.name=='scripts' else Path.cwd()
out=root/'output'/'B_v46'
out.mkdir(parents=True,exist_ok=True)
source=root/'manuscript' if (root/'manuscript').exists() else root/'v46'
ref=os.getenv('GITHUB_SHA','editorial/b-thinning-v46')
url='https://github.com/zuizui0223/island-B/blob/'+ref+'/'
import posixpath
def convert_links(s):
 return re.sub(r'\]\(([^ )]+)\)', lambda m: m.group() if m[1].startswith(('http:','https:','#','mailto:')) else ']('+url+posixpath.normpath('manuscript/'+m[1])+')',s)
def build(name, landscape=False):
 s=(source/(name+'.md')).read_text()
 # References are unnumbered bibliography paragraphs, not bullet list.
 if '## References\n' in s:
  a,b=s.split('## References\n',1)
  s=a+'## References\n'+re.sub(r'^- ', '',b,flags=re.M)
 s=convert_links(s)
 path=out/(name+'.docx')
 subprocess.run(['pandoc','--from=gfm','--to=docx','-o',str(path)],input=s,text=True,check=True)
 doc=Document(path)
 for sec in doc.sections:
  if landscape:
   sec.orientation=WD_ORIENT.LANDSCAPE; sec.page_width=Inches(11.7);sec.page_height=Inches(8.3)
  else:
   sec.page_width=Inches(8.3);sec.page_height=Inches(11.7)
  sec.top_margin=sec.bottom_margin=Inches(.8 if landscape else 1)
  sec.left_margin=sec.right_margin=Inches(.7 if landscape else 1)
  page=sec.footer.paragraphs[0];page.alignment=WD_ALIGN_PARAGRAPH.CENTER
  r=page.add_run();field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');r._r.addnext(field)
 for style in doc.styles:
  if style.type in (1,2):
   style.font.name='Times New Roman';style.font.color.rgb=RGBColor(0,0,0)
   style.font.size=Pt(11 if landscape else 12)
   if style.element.rPr is not None:
    fonts=style.element.rPr.rFonts
    if fonts is not None:
     for attr in ('asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme'):fonts.attrib.pop(qn('w:'+attr),None)
 for name2,size in [('Title',18),('Heading 1',18),('Heading 2',15),('Heading 3',13),('Heading 4',12)]:
  st=next((x for x in doc.styles if x.name.lower()==name2.lower()),None);
  if st is None:continue
  st.font.size=Pt(size);st.font.bold=True;st.paragraph_format.keep_with_next=True
 normal=doc.styles['Normal'];normal.paragraph_format.line_spacing=1.15 if landscape else 1.5;normal.paragraph_format.space_after=Pt(5)
 for p in doc.paragraphs:
  if p.style.name in ('Body Text','First Paragraph','Normal'):p.paragraph_format.line_spacing=1.15 if landscape else 1.5
  if p.text.startswith('Table S') and landscape:p.paragraph_format.keep_with_next=True
 for t in doc.tables:
  # Equal widths are a safe fallback for mixed textual/numeric columns in wide SI.
  t.autofit=False
  usable=doc.sections[0].page_width-doc.sections[0].left_margin-doc.sections[0].right_margin
  n=len(t.columns)
  for c in t.columns:c.width=int(usable/n)
  for i,row in enumerate(t.rows):
   pr=row._tr.get_or_add_trPr()
   if i==0: pr.append(OxmlElement('w:tblHeader'))
   pr.append(OxmlElement('w:cantSplit'))
   for cell in row.cells:
    cell.width=int(usable/n)
    for p in cell.paragraphs:
     p.paragraph_format.line_spacing=1.05;p.paragraph_format.space_after=Pt(2)
     for r in p.runs:r.font.size=Pt(9 if n>=8 else 10);r.font.name='Times New Roman'
 doc.save(path)
 # Reopen to check that native table count is retained and file is valid.
 assert len(Document(path).tables)==len(doc.tables)
 print(path.name,len(doc.paragraphs),'paragraphs',len(doc.tables),'tables')
 return path
files=[build('MANUSCRIPT_B_V46'),build('SUPPLEMENT_B_V46',True)]
if os.getenv('BUILD_PDF','1')=='1':
 soffice=os.getenv('SOFFICE','libreoffice')
 subprocess.run([soffice,'-env:UserInstallation=file:///tmp/b-v46-lo-'+str(os.getpid()),'--headless','--convert-to','pdf','--outdir',str(out),*[str(p) for p in files]],check=True,timeout=240)
 for p in files:assert p.with_suffix('.pdf').stat().st_size>10000
figs={
 'Figure_1.svg':'figures/repertoire_v46/concept.svg',
 'Figure_2.svg':'figures/focused_review/figure_1.svg',
 'Figure_3.svg':'figures/repertoire_v37/figure_3_v37.svg',
 'Figure_4.svg':'figures/repertoire_v37/figure_4_v37.svg',
 'Figure_S1.svg':'figures/focused_review/figure_2.svg',
 'Figure_S2.svg':'figures/focused_review/figure_3.svg',
 'Figure_S3.svg':'figures/focused_review/figure_4.svg',
 'Figure_S4.svg':'figures/joint_repertoire_review/figure_5.svg',
}
if (root/'manuscript').exists():
 for name,src in figs.items():
  shutil.copyfile(root/src,out/name)
 for f in ('MANUSCRIPT_B_V46.md','SUPPLEMENT_B_V46.md','FIGURE_CAPTIONS_B_V46.md','COVER_LETTER_B_V46.md'):
  shutil.copyfile(source/f,out/f)
 shutil.copyfile(root/'docs/B_V46_REVIEW_CHECKLIST.md',out/'REVIEW_CHECKLIST.md')
 for f in sorted(out.iterdir()):
  print(hashlib.sha256(f.read_bytes()).hexdigest(),f.name)
