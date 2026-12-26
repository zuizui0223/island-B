import csv, gzip, hashlib, io, json, re, tempfile, zipfile
from pathlib import Path
import requests
S=requests.Session();S.headers.update({'User-Agent':'Island-B-public-source-schema-audit/1.0','Accept':'application/json'})
CAP=300_000_000
def get(url):
    r=S.get(url,timeout=(20,90));r.raise_for_status();return r.json()
def fetch(url,filename,expected,size):
    assert 0<size<=CAP
    h=hashlib.md5();n=0
    with S.get(url,stream=True,timeout=(20,120),headers={'Accept':'*/*'}) as r:
        r.raise_for_status()
        with open(filename,'wb') as f:
            for b in r.iter_content(1024*1024):
                if not b:continue
                n+=len(b);assert n<=CAP;h.update(b);f.write(b)
    assert n==size and h.hexdigest()==expected,(n,size,h.hexdigest(),expected)
    return h.hexdigest()
def columns(f,sep):
    line=f.readline(65536)
    if isinstance(line,bytes):line=line.decode('utf-8-sig',errors='replace')
    return next(csv.reader([line],delimiter=sep))
def inspect(p,key):
    lower=key.lower()
    if lower.endswith('.zip'):
        with zipfile.ZipFile(p) as z:
            names=[(x.filename,x.file_size) for x in z.infolist() if not x.is_dir()]
            candidates=[x for x,n in names if x.lower().endswith(('.csv','.tsv','.txt')) and n>1000 and not x.startswith('__MACOSX')]
            candidates.sort(key=lambda x: (not bool(re.search('globi|bee.*plant|interact|trait',x,re.I)),x))
            headers={}
            for x in candidates[:8]:
                with z.open(x) as f:headers[x]=columns(f,'\t' if x.lower().endswith('.tsv') else ',')
            return {'members':names[:150],'members_count':len(names),'headers':headers}
    if lower.endswith(('.csv','.tsv','.txt','.csv.gz','.tsv.gz')):
        opener=gzip.open if lower.endswith('.gz') else open
        with opener(p,'rb') as f:return {'header':columns(f,'\t' if '.tsv' in lower else ',')}
    return {'note':'non-CSV format; schema not inferred'}
def zenodo(tmp,out):
    m=get('https://zenodo.org/api/records/18303036')
    assert str(m['id'])=='18303036'
    out.update({'doi':m['doi'],'version':m['metadata'].get('version'),'license':m['metadata'].get('license'),'files':[],'audits':[]})
    files=m['files']
    for f in files:out['files'].append({k:f.get(k) for k in ['key','size','checksum']})
    # Inspect at most one likely data bundle, never a raw dump exceeding the preflight cap.
    candidates=[f for f in files if f['size']<=CAP and re.search(r'\.(zip|csv|tsv|csv\.gz|tsv\.gz)$',f['key'],re.I) and not re.search('figure|plot|map|script|code',f['key'],re.I)]
    candidates.sort(key=lambda f:(not bool(re.search('globi|bee.*plant|interact|data',f['key'],re.I)),-f['size']))
    if not candidates:out['status']='metadata_only_no_candidate_under_cap';return
    f=candidates[0];alg,md=f['checksum'].split(':',1);assert alg=='md5'
    p=tmp/'zenodo';fetch(f['links']['self'],p,md,f['size'])
    out['audits'].append({'file':f['key'],'md5':md,**inspect(p,f['key'])})
    out['status']='checksum_and_schema_verified'
def brazil(tmp,out):
    m=get('https://api.figshare.com/v2/articles/7100525/versions/4')
    out.update({'doi':m.get('doi'),'license':m.get('license'),'files':[{k:f.get(k) for k in ['name','size','computed_md5','id']} for f in m['files']]})
    f=next(f for f in m['files'] if f['name']=='Brazilian_bees_traits.csv')
    assert f['computed_md5']=='41330dd3eb540de886b5df3666a08ec5' and f['size']==230011
    p=tmp/'brazil';fetch(f['downloadUrl'] if 'downloadUrl' in f else f['download_url'],p,f['computed_md5'],f['size'])
    out['audit']={'file':f['name'],'md5':f['computed_md5'],**inspect(p,f['name'])}
    out['status']='checksum_and_schema_verified'
def main():
    ans={}
    with tempfile.TemporaryDirectory() as t:
        for k,fn in [('global_globi_curated_3_1',zenodo),('brazil_bee_traits_v4',brazil)]:
            a={};ans[k]=a
            try:fn(Path(t),a)
            except Exception as e:a.update(status='source_blocker',error=type(e).__name__,detail=str(e)[:300])
    out=Path('source-audit.json');out.write_text(json.dumps(ans,ensure_ascii=False,indent=2)+'\n')
    print('V72_SOURCE_AUDIT',json.dumps(ans,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
