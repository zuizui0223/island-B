"""Public source audit and table layout inventory, no outcome computations."""
import hashlib, io, json, re, subprocess, zipfile
from pathlib import Path
import requests
from lxml import etree
from docx import Document
O=Path("results112"); O.mkdir(exist_ok=True)
sources={
"pueppke1999_pdf":"https://access.archive-ouverte.unige.ch/access/metadata/2d0a8352-498e-451a-998b-bf1fd1c2a08f/download",
"bala2001_pdf":"https://onlinelibrary.wiley.com/doi/pdfdirect/10.1046/j.1469-8137.2001.00059.x",
"msiza2025_xml":"https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12654437/fullTextXML",
"msiza2025_supp":"https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12654437/supplementaryFiles",
}
s=requests.Session();s.headers["User-Agent"]="island-B research source audit"
report={}
def digest(b):return hashlib.sha256(b).hexdigest()
def docx_tables(name,data):
    doc=Document(io.BytesIO(data))
    o=[]
    for i,t in enumerate(doc.tables):
        rows=[[c.text for c in row.cells] for row in t.rows]
        o.append(dict(index=i,nrows=len(rows),ncols=len(rows[0]) if rows else 0,first_rows=rows[:3]))
        (O/f"{name}_table{i}.json").write_text(json.dumps(rows,ensure_ascii=False,indent=2))
    return o
def inventory_zip(data):
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        items=[]
        for m in z.infolist():
            if m.is_dir():continue
            b=z.read(m); name=Path(m.filename).name
            x={"name":m.filename,"bytes":len(b),"sha256":digest(b)}
            if name=="microorganisms-13-02463-s001.zip":x["members"]=inventory_zip(b)
            elif name.lower().endswith(".docx"):
                (O/name).write_bytes(b);x["tables"]=docx_tables(name,b)
                doc=Document(io.BytesIO(b))
                x["legend"]=[p.text for p in doc.paragraphs if p.text.strip()][:15]
            elif name.lower().endswith((".xlsx",".pdf",".doc",".csv")):
                (O/name).write_bytes(b)
            items.append(x)
    return items
def tx(x):return " ".join("".join(x.itertext()).split())
for name,url in sources.items():
    try:
        res=s.get(url,timeout=(15,80));r={"url":url,"status_http":res.status_code,"content_type":res.headers.get("content-type")}
        report[name]=r
        if not res.ok:continue
        b=res.content;r.update(bytes=len(b),sha256=digest(b))
        if name.endswith("_pdf"):
            assert b.startswith(b"%PDF"),"not a PDF"
            f=O/(name+".pdf");f.write_bytes(b); txt=f.with_suffix(".txt")
            subprocess.run(["pdftotext","-layout",str(f),str(txt)],check=True)
            pages=txt.read_text(errors="replace").split("\f")
            r["page_count"]=len([p for p in pages if p.strip()])
            r["table_pages"]=[i+1 for i,p in enumerate(pages) if re.search(r"Table\s+[12]\.?(?:\s|$)",p)]
            for i in r["table_pages"][:2]:
                lines=pages[i-1].splitlines(); ids=[j for j,l in enumerate(lines) if re.search(r"Table\s+[12]\.?",l)]
                for j in ids[:1]:print("LAYOUT",name,"page",i,"\n"+"\n".join(lines[max(0,j-2):j+13]))
        elif name.endswith("_xml"):
            root=etree.fromstring(b,parser=etree.XMLParser(resolve_entities=False,no_network=True))
            assert root.xpath("//*[local-name()='article-id'][@pub-id-type='doi']/text()")[0]=="10.3390/microorganisms13112463"
            (O/(name+".xml")).write_bytes(b)
            tabs=[]
            for t in root.xpath("//*[local-name()='table-wrap']"):
                rows=[[tx(c) for c in row.xpath("./*[local-name()='th' or local-name()='td']")] for row in t.xpath(".//*[local-name()='tr']")]
                label=tx(t.xpath("./*[local-name()='label']")[0]) if t.xpath("./*[local-name()='label']") else t.get("id","table")
                rws=[{"cells":[{"text":tx(c),"rowspan":c.get("rowspan"),"colspan":c.get("colspan")} for c in row.xpath("./*[local-name()='th' or local-name()='td']")]} for row in t.xpath(".//*[local-name()='tr']")]
                (O/f"msiza_{t.get('id',len(tabs))}.json").write_text(json.dumps(rws,ensure_ascii=False,indent=2))
                tabs.append({"label":label,"id":t.get("id"),"rows":len(rows),"first_rows":rows[:4]})
            r["tables"]=tabs
            r["supplementary"]=[{"href":x.get("{http://www.w3.org/1999/xlink}href"),"text":tx(x)[:200]} for x in root.xpath("//*[local-name()='supplementary-material']")]
        elif name.endswith("_supp"):
            assert zipfile.is_zipfile(io.BytesIO(b)),"not a zip"
            r["members"]=inventory_zip(b)
        r["status"]="acquired"
    except Exception as e:
        report.setdefault(name,{"url":url})["error"]=f"{type(e).__name__}: {e}"
(O/"AUDIT.json").write_text(json.dumps(report,ensure_ascii=False,indent=2))
print("V112_AUDIT",json.dumps(report,ensure_ascii=False))
assert any(z.get("status")=="acquired" for z in report.values()),"no public original data obtained"
