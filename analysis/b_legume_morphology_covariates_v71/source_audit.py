#!/usr/bin/env python3
"""Retrieve licensed Fabales V3 workbook and audit exact schema without fitting models."""
import hashlib,io,json
from pathlib import Path
import requests,openpyxl
MD='https://data.mendeley.com/public-api/datasets/hh42swfh9w'
EXPECTED='3a047fe77465c50d86f3b484add9e8ebb6d3523c2ba5521e1040780e5c112be3'
s=requests.Session()
s.headers['User-Agent']='Island-B-Fabales-source-audit/1.0'
def get(url,**kw):
    r=s.get(url,timeout=120,**kw);r.raise_for_status();return r
m=get(MD,params={'version':3}).json()
assert m['version']==3 and m['doi']['id']=='10.17632/hh42swfh9w.3'
assert m['data_licence']['short_name']=='CC BY 4.0'
files=get(MD+'/files',params={'folder_id':'root','version':3}).json()
assert len(files)==1 and files[0]['id']=='30023562-0408-4262-81ee-347e552a7c5a'
f=files[0]['content_details'];assert f['sha256_hash']==EXPECTED
b=get(f['download_url']).content
assert hashlib.sha256(b).hexdigest()==EXPECTED and len(b)==266569
book=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
audit={'doi':m['doi']['id'],'license':m['data_licence']['short_name'],'sha256':EXPECTED,'sheets':{}}
for sheet in book:
    rs=list(sheet.values)
    # Inspect header rows and first few nonempty data records, retaining cell positions.
    shown=[]
    for j,row in enumerate(rs[:16]):
        shown.append({'row':j+1,'values':{str(i+1):str(v)[:250] for i,v in enumerate(row) if v is not None}})
    audit['sheets'][sheet.title]={'rows':sheet.max_row,'columns':sheet.max_column,'first16':shown}
out=Path('/tmp/b70');out.mkdir(exist_ok=True)
(out/'fabales.xlsx').write_bytes(b)
(out/'schema.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False)+'\n')
print('B70_FABALES_SOURCE',json.dumps(audit,ensure_ascii=False),flush=True)
