"""Recover a pinned experimental AF workbook from official open-data routes and audit supplemental archives.

No login, no access-control bypass. Only exact expected workbook bytes are admitted.
"""
import hashlib,io,json,sys,zipfile,xml.etree.ElementTree as ET
from pathlib import Path
import requests,pandas as pd
P=Path(sys.argv[1]);P.mkdir(parents=True,exist_ok=True)
O=Path(sys.argv[2]);O.mkdir(parents=True,exist_ok=True)
expected='cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0'
audit={}
def sha(b):return hashlib.sha256(b).hexdigest()
def get(url,params=None):
    r=requests.get(url,params=params,timeout=(15,65));r.raise_for_status();return r.content
def admit(b,label):
    a={'sha256':sha(b),'bytes':len(b),'accepted':sha(b)==expected};audit[label]=a
    if a['accepted']:(P/'raz.xlsx').write_bytes(b)
    return a['accepted']
def attempt(label,fn):
    try:fn()
    except Exception as e:audit[label]={'status':'unavailable_or_schema_mismatch','error':str(e)[:270]}
if (P/'raz.xlsx').exists():
    if not admit((P/'raz.xlsx').read_bytes(),'existing'):(P/'raz.xlsx').unlink()
def s3():
    base='https://pmc-oa-opendata.s3.amazonaws.com/'
    raw=get(base,{'list-type':'2','prefix':'PMC5095580'})
    root=ET.fromstring(raw)
    keys=[e.text for e in root.findall('.//{*}Key')]
    candidates=[k for k in keys if k and k.endswith('ncomms13313-s2.xlsx')]
    audit['pmc_list']={'key_count':len(keys),'matching_keys':candidates}
    for k in candidates:
        if admit(get(base+k),'pmc_s3:'+k):break
if not (P/'raz.xlsx').exists():attempt('pmc_s3',s3)
# Separate public 2018 release of overlapping source measurements: record schema,
# do not merge averaged indices until published denominator and study IDs are confirmed.
def dryad():
    doi='10.5061/dryad.89pd54f'
    d=json.loads(get('https://datadryad.org/api/v2/datasets/doi%3A'+doi.replace('/','%2F')))
    link=d['_links']['stash:version']['href']
    v=json.loads(get('https://datadryad.org'+link if link.startswith('/') else link))
    link=v['_links']['stash:files']['href']
    f=json.loads(get('https://datadryad.org'+link if link.startswith('/') else link))
    audit['dryad_metadata']={'doi':doi,'files':[{'path':x.get('path'),'size':x.get('size'),'digest':x.get('digest')} for x in f['_embedded']['stash:files']]}
    for x in f['_embedded']['stash:files']:
        name=x.get('path','')
        if not name.lower().endswith(('.csv','.txt')):continue
        lk=x.get('_links',{}).get('stash:download',{}).get('href')
        if not lk:continue
        try:
            b=get('https://datadryad.org'+lk if lk.startswith('/') else lk)
            if name.endswith('.csv'):
                q=pd.read_csv(io.BytesIO(b),encoding='latin1')
                audit['dryad_csv']={'file':name,'rows':len(q),'columns':list(q.columns),'sha256':sha(b)}
            else:audit['dryad_readme']={'file':name,'sha256':sha(b),'text':b.decode('utf-8',errors='replace')[:9000]}
        except Exception as e:audit['dryad_file:'+name]={'status':'unavailable','error':str(e)[:200]}
attempt('dryad',dryad)
# 2025 GloPL-derived AF data: audit schema/provenance; categorical scores may be
# literature classifications rather than measured ratios and are not pooled.
def figshare():
    rec=json.loads(get('https://api.figshare.com/v2/articles/27123633/versions/1'))
    audit['lin2025']={'doi':rec.get('doi'),'files':[]}
    for f in rec['files']:
        name=f['name'];log={'name':name,'id':f['id'],'size':f['size'],'md5':f.get('computed_md5')}
        audit['lin2025']['files'].append(log)
        if f['size']>20000000 or not name.lower().endswith(('.csv','.xlsx','.xls','.txt')):continue
        try:
            b=get(f['downloadUrl']);assert hashlib.md5(b).hexdigest()==f['computed_md5']
            log['sha256']=sha(b)
            if name.lower().endswith(('.xlsx','.xls')):
                q=pd.read_excel(io.BytesIO(b),sheet_name=None)
                log['sheets']={k:{'rows':len(v),'columns':list(map(str,v.columns))} for k,v in q.items()}
            elif name.lower().endswith('.csv'):
                q=pd.read_csv(io.BytesIO(b));log['rows']=len(q);log['columns']=list(q.columns)
            else:log['text']=b.decode('utf-8',errors='replace')[:7000]
        except Exception as e:log['error']=str(e)[:200]
attempt('lin2025',figshare)
audit['strict_AF_workbook_available']=(P/'raz.xlsx').exists()
(O/'AF_SOURCE_AUDIT.json').write_text(json.dumps(audit,indent=2,default=str))
print('AF_SOURCE_AUDIT',json.dumps(audit,default=str),flush=True)
