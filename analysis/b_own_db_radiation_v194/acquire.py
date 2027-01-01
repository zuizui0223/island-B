"""Acquire independent radiation and measured pollinator morphology sources.
No owner data transmitted, no inference from metadata-only records.
Retain canonical checksums and file/sheet inventories for owner integration."""
import hashlib,json,pathlib,time,zipfile,io
import requests
from openpyxl import load_workbook
OUT=pathlib.Path('b_v194_public_sources');OUT.mkdir(exist_ok=True)
S=requests.Session();S.headers['User-Agent']='island-B public-data reproducibility contact via GitHub'
def get(url,timeout=180):
    for i in range(3):
        try:
            r=S.get(url,timeout=(20,timeout));r.raise_for_status();return r
        except Exception as e:
            if i==2:raise
            time.sleep(2**(i+1))
def inventory(path):
    out={'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            out['members']=[{'path':m.filename,'bytes':m.file_size} for m in z.infolist()]
    if path.suffix.lower() in ['.xlsx','.xlsm']:
        try:
            w=load_workbook(path,read_only=True,data_only=True)
            out['sheets']=[dict(name=s.title,rows=s.max_row,cols=s.max_column,first_row=[str(v)[:180] for v in next(s.values,())]) for s in w]
        except Exception as e:out['xlsx_error']=type(e).__name__
    return out
records=[('Bree2026','15680633'),('Roeble2024_code','11119678'),('bee_morphology_primary','10139286'),('Safeguard_european_pollinators','8300431')]
receipt={'sources':{},'scope':'public acquisition only, not incorporated into v194 regression'}
for k,rid in records:
    d=OUT/k;d.mkdir(exist_ok=True)
    try:
        r=get('https://zenodo.org/api/records/'+rid).json()
        (d/'metadata.json').write_text(json.dumps(r,indent=2))
        files=[]
        for f in r.get('files',[]):
            name=pathlib.Path(f['key']).name
            resp=get(f['links']['self']);raw=resp.content
            algo,expected=f['checksum'].split(':',1);assert hashlib.new(algo,raw).hexdigest()==expected
            p=d/name;p.write_bytes(raw)
            files.append({'file':name,'source_checksum':f['checksum'],**inventory(p)})
        receipt['sources'][k]={'doi':r.get('doi'),'title':r.get('metadata',{}).get('title'),'files':files,'status':'acquired' if files else 'no_file'}
    except Exception as e:
        receipt['sources'][k]={'status':'failed','error':str(e)[:300]}
try:
    d=OUT/'Roeble2024_supplement';d.mkdir(exist_ok=True)
    p=d/'supplementaryFiles.zip';p.write_bytes(get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11343744/supplementaryFiles').content)
    assert zipfile.is_zipfile(p)
    receipt['sources']['Roeble2024_supplement']={'status':'acquired',**inventory(p)}
    with zipfile.ZipFile(p) as z:
        for f in z.infolist():
            if f.filename.lower().endswith('.xlsx'):
                a=d/pathlib.Path(f.filename).name;a.write_bytes(z.read(f))
                receipt['sources']['Roeble2024_supplement'].setdefault('workbooks',[]).append({'file':a.name,**inventory(a)})
except Exception as e:receipt['sources']['Roeble2024_supplement']={'status':'failed','error':str(e)[:300]}
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt,indent=2)[:18000])
assert any(s['status']=='acquired' for s in receipt['sources'].values()),'No public source acquired'
