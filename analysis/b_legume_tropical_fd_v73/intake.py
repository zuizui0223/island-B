"""Pinned supplement and Kenya independent network data inventory."""
import re,json,sys,hashlib,pathlib,zipfile,io
import requests
import pandas as pd
p=pathlib.Path(sys.argv[1]);o=p/'results';o.mkdir(exist_ok=True)
s=requests.Session();s.headers['User-Agent']='island-B research data audit'
report=[]
def get(url,expected=None):
    try:
        r=s.get(url,timeout=60);r.raise_for_status()
        md5=hashlib.md5(r.content).hexdigest()
        if expected: assert md5==expected,(md5,expected)
        report.append(dict(url=url,resolved=r.url,bytes=len(r.content),md5=md5,sha256=hashlib.sha256(r.content).hexdigest()))
        print('GET_OK',url,len(r.content),md5,flush=True)
        return r.content
    except Exception as e:
        print('GET_FAIL',url,repr(e),flush=True);report.append(dict(url=url,error=str(e)));return None
def schema(data,name):
    if data is None:return
    if zipfile.is_zipfile(io.BytesIO(data)):
        z=zipfile.ZipFile(io.BytesIO(data))
        if '[Content_Types].xml' in z.namelist() and any(n.startswith('xl/') for n in z.namelist()):
            x=pd.ExcelFile(io.BytesIO(data),engine='openpyxl')
            for sheet in x.sheet_names:
                d=pd.read_excel(x,sheet_name=sheet,header=None)
                print('EXCEL_SCHEMA',name,sheet,d.shape,d.head(8).to_json(orient='values',force_ascii=False),flush=True)
        else:
            print('ZIP_MEMBERS',name,z.namelist()[:100],flush=True)
            for v in z.infolist():
                if v.file_size<50_000_000 and re.search(r'\.(xlsx|csv|tsv|txt)$',v.filename,re.I):
                    schema(z.read(v),v.filename)
    elif name.lower().endswith(('.csv','.tsv','.txt')):
        print('TEXT_HEAD',name,data[:2000].decode('utf8','replace'),flush=True)
    else:print('OTHER_FORMAT',name,data[:30],flush=True)
# Crossref confirmed has-part DOI; public Figshare metadata supplied MD5.
x=get('https://ndownloader.figshare.com/files/28958532','8726ba4fbdc4cbf9ba649c129d6d0fab')
assert x is not None,'Raiol supplement unavailable'
(p/'raiol.xlsx').write_bytes(x);schema(x,'raiol.xlsx')
# BBTD source provenance using prior exact parser encoding.
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_legume_tropical_fd_v70'))
from exposure import readcsv,tidy
b=readcsv(p/'bbtd.csv');b.columns=[tidy(c) for c in b.columns]
ref='intertegulardistancereferences';mask=b[ref].astype(str).str.contains(r'raiol|699649',case=False,regex=True)
print('BBTD_RAIOL',int(mask.sum()),b.loc[mask,ref].value_counts().to_dict(),flush=True)
b.loc[mask,['genus','specificepithet',ref]].to_csv(o/'BBTD_RAIOL_REFERENCES.csv',index=False)
# New candidate: Kenya original 50-site year-long community survey, no formal admission.
# Dzekashu et al. 2023 primary paper explicitly links this DOI.
d=get('https://api.figshare.com/v2/articles/19763545')
if d is not None:
    meta=json.loads(d)
    print('KENYA_METADATA',json.dumps({k:meta.get(k) for k in ['id','title','doi','description','files','version']},ensure_ascii=False)[:10000],flush=True)
    assert '19763545' in str(meta.get('doi','')) or '10.1002/ece3.10060' in str(meta), 'DOI mismatch'
    for f in meta.get('files',[]):
        if not f.get('download_url') or f.get('size',0)>50_000_000:continue
        data=get(f['download_url'],f.get('computed_md5') or f.get('supplied_md5'))
        try:schema(data,f['name'])
        except Exception as e:print('KENYA_SCHEMA_ERROR',f['name'],repr(e),flush=True)
(o/'SOURCE_HASHES.json').write_text(json.dumps(report,indent=2,ensure_ascii=False))
print('SOURCE_SCHEMA_DONE',flush=True)
