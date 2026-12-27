"""Best effort retrieval of the public PolLimCrop data (crop sensitivity only)."""
import hashlib, io, json, sys, zipfile
from pathlib import Path
import requests
import pandas as pd
import xml.etree.ElementTree as ET
root,out=map(Path,sys.argv[1:]); out.mkdir(parents=True,exist_ok=True)
log={'doi':'10.6084/m9.figshare.c.6640595.v1','attempts':[]}
required={'species','scale','supplement_type','fs_bag_m','fs_sup_m','article_code'}
def get(url):
    r=requests.get(url,timeout=(10,35));r.raise_for_status()
    if len(r.content)>70_000_000:raise ValueError('download too large')
    return r
def decode(b,url):
    members=[]
    if zipfile.is_zipfile(io.BytesIO(b)):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            members=[(i.filename,z.read(i)) for i in z.infolist() if i.filename.lower().endswith(('.csv','.tsv','.txt')) and i.file_size<30_000_000]
    else:members=[(url,b)]
    for member,data in members:
        for encoding in ['utf-8-sig','latin1']:
            try:
                x=pd.read_csv(io.BytesIO(data),sep=None,engine='python',encoding=encoding,decimal=',')
                x.columns=x.columns.str.strip().str.lower().str.replace(' ','_',regex=False)
                if len(x)!=1169 or not required<=set(x):continue
                x.to_csv(root/'pollimcrop.csv',index=False)
                log.update(status='recovered',url=url,member=member,rows=len(x),source_sha256=hashlib.sha256(data).hexdigest(),download_sha256=hashlib.sha256(b).hexdigest(),columns=list(x.columns))
                return True
            except (ValueError,UnicodeError,pd.errors.ParserError):pass
    return False
ok=False
urls=['https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41597-023-02797-6/MediaObjects/41597_2023_2797_MOESM1_ESM.zip','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10724254/supplementaryFiles']
try:
    base='https://pmc-oa-opendata.s3.amazonaws.com/'
    r=get(base+'?list-type=2&prefix=PMC10724254')
    for e in ET.fromstring(r.content).iter():
        if e.tag.endswith('}Key') and e.text and e.text.lower().endswith(('.zip','.csv')):
            urls.insert(0,base+e.text)
except Exception as e:log['attempts'].append({'route':'PMC S3 listing','error':str(e)})
for url in urls:
    try:
        ok=decode(get(url).content,url)
        log['attempts'].append({'url':url,'schema_match':ok})
        if ok:break
    except Exception as e:log['attempts'].append({'url':url,'error':str(e)})
if not ok:
    try:
        base='https://api.figshare.com/v2/'
        try:articles=get(base+'collections/6640595/versions/1/articles').json()
        except Exception:articles=get(base+'collections/6640595/articles').json()
        for a in articles[:8]:
            item=get(base+'articles/'+str(a['id'])).json()
            for f in item.get('files',[]):
                if not f['name'].lower().endswith(('.csv','.tsv','.zip','.txt')):continue
                url=f['downloadUrl']; b=get(url).content
                md5=f.get('computed_md5') or f.get('supplied_md5')
                if md5 and hashlib.md5(b).hexdigest()!=md5:raise ValueError('Figshare checksum mismatch')
                ok=decode(b,url)
                log['attempts'].append({'url':url,'schema_match':ok})
                if ok:break
            if ok:break
    except Exception as e:log['attempts'].append({'route':'Figshare collection','error':str(e)})
if not ok:log['status']='not_recovered_or_schema_mismatch'
(out/'POLLimCrop_RECOVERY.json').write_text(json.dumps(log,indent=2))
print(json.dumps(log),flush=True)
