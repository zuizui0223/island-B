import urllib.request as ur, json, hashlib, sys, re, zipfile, io
from pathlib import Path
import pandas as pd
p=Path(sys.argv[1]);o=p/'results';o.mkdir(parents=True,exist_ok=True)
def get(url):
    with ur.urlopen(ur.Request(url,headers={'User-Agent':'island-B reproducibility audit/1.0'}),timeout=45) as r:return r.read()
url='https://zenodo.org/api/records/12804769'
d=json.loads(get(url));m=d['metadata']
print('ZENODO_META',json.dumps({k:m.get(k) for k in ['title','creators','description','publication_date','license','related_identifiers','version']},ensure_ascii=False),flush=True)
assert str(d.get('doi') or m.get('doi')).lower()=='10.5281/zenodo.12804769'
assert 'Kilimanjaro' in m['title']
report=[]
def preview(n,b):
    print('FILE',n,'bytes',len(b),'sha256',hashlib.sha256(b).hexdigest(),flush=True)
    if n.lower().endswith(('.csv','.tsv','.txt','.tab','.md')):
        for enc in ['utf-8-sig','cp1252']:
            try:txt=b.decode(enc);break
            except UnicodeDecodeError:continue
        print('PREVIEW',n,repr(txt[:4500]),flush=True)
        (p/Path(n).name).write_bytes(b)
    elif n.lower().endswith(('.xlsx','.xls')):
        x=pd.ExcelFile(io.BytesIO(b))
        for sheet in x.sheet_names:
            z=x.parse(sheet,header=None,nrows=8)
            print('XLS_PREVIEW',n,sheet,z.to_string(index=False,header=False),flush=True)
        (p/Path(n).name).write_bytes(b)
    elif n.lower().endswith('.zip'):
        z=zipfile.ZipFile(io.BytesIO(b))
        for f in z.infolist():
            if not f.is_dir() and f.file_size<50_000_000:preview(f.filename,z.read(f))
    else: print('OTHER_FILE',n,flush=True)
for f in d['files']:
    print('ZENODO_FILE_META',json.dumps(f,ensure_ascii=False),flush=True)
    b=get(f['links']['self']);algo,expected=f['checksum'].split(':',1);assert hashlib.new(algo,b).hexdigest()==expected
    report.append(dict(name=f['key'],bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),checksum=f['checksum']))
    preview(f['key'],b)
(o/'ZENODO_MANIFEST.json').write_text(json.dumps({'doi':d.get('doi'),'metadata':m,'files':report},ensure_ascii=False,indent=2))
print('SOURCE_RECOVERED',len(report),flush=True)
