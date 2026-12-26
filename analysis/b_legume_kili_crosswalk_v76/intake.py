"""Recover public original companion supplements and KiLi datasets; no trait admission."""
import urllib.request as ur,urllib.parse as up,json,hashlib,sys,zipfile,io,re,concurrent.futures as cf
from pathlib import Path
import pandas as pd
p=Path(sys.argv[1]);out=p/'results';out.mkdir(parents=True,exist_ok=True)
def get(url):
    with ur.urlopen(ur.Request(url,headers={'User-Agent':'island-B reproducibility audit/1.0'}),timeout=35) as r:return r.read(50_000_000),r.headers.get('Content-Type')
def search(q):
    url='https://api.datacite.org/dois?query='+up.quote(q)+'&page[size]=100'
    d=json.loads(get(url)[0])
    return [{'doi':x['id'],'title':x['attributes'].get('titles'),'url':x['attributes'].get('url'),'creators':[c.get('name') for c in x['attributes'].get('creators',[])]} for x in d['data']]
queries=['creators.nameIdentifiers.nameIdentifier:"0000-0002-7813-8806" AND Kilimanjaro','Kilimanjaro AND ("wild bees" OR "bee species" OR "bee abundance")','relatedIdentifiers.relatedIdentifier:"10.1594/PANGAEA.894721" AND bee','relatedIdentifiers.relatedIdentifier:"10.1002/ece3.6056"']
report={}
for q in queries:
    try:
        hits=search(q);report[q]=hits
        for h in hits:
            if re.search(r'bee|pollinat|classen|claßen',str(h['title']),re.I):print('DATA_HIT',json.dumps(h,ensure_ascii=False),flush=True)
    except Exception as e:report[q]={'error':str(e)}
urls={'europe_pmc_supp':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7042760/supplementaryFiles','europe_pmc_xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7042760/fullTextXML'}
for k,u in urls.items():
    try:
        raw,ct=get(u);report[k]={'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest(),'type':ct}
        print('PMC_SOURCE',k,report[k],flush=True)
        if k.endswith('xml'):
            txt=raw.decode('utf-8',errors='replace')
            print('SUPP_LINKS',re.findall(r'<supplementary-material.*?</supplementary-material>',txt,re.S)[:20],flush=True)
        else:
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                for f in z.infolist():
                    if f.is_dir():continue
                    n=Path(f.filename).name;b=z.read(f);print('SUPP_FILE',n,len(b),hashlib.sha256(b).hexdigest(),flush=True)
                    if n.lower().endswith(('.xlsx','.xls')):
                        x=pd.ExcelFile(io.BytesIO(b))
                        for sheet in x.sheet_names:
                            print('SUPP_SHEET',n,sheet,x.parse(sheet,header=None,nrows=7).to_string(index=False,header=False),flush=True)
                        (p/n).write_bytes(b)
                    elif n.lower().endswith(('.csv','.txt','.tsv')):
                        print('SUPP_TEXT',n,repr(b[:3500]),flush=True);(p/n).write_bytes(b)
                    elif n.lower().endswith('.docx'):
                        zz=zipfile.ZipFile(io.BytesIO(b));from xml.etree import ElementTree as ET
                        doc=ET.fromstring(zz.read('word/document.xml'));texts=[x.text for x in doc.iter() if x.tag.endswith('}t') and x.text]
                        j=' '.join(texts);print('DOCX_RELEVANT',n,[(m.start(),j[max(0,m.start()-250):m.start()+450]) for m in list(re.finditer(r'head width|sex|female|male|morphospecies|specimen|intertegular',j,re.I))[:22]],flush=True)
                        (p/n).write_bytes(b)
    except Exception as e:report[k]={'error':str(e)};print('PMC_ERROR',k,repr(e),flush=True)
(out/'SOURCE_DISCOVERY.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
