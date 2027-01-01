"""Reacquire public experimental data; no owner records transmitted."""
import hashlib,json,pathlib,concurrent.futures,io,zipfile,tarfile
import requests
P=pathlib.Path('b_v197_sources');P.mkdir(exist_ok=True)
def get(u): 
 r=requests.get(u,timeout=(15,75),headers={'User-Agent':'IslandB research verification'});r.raise_for_status();return r.content
def save(d,k,b,md5=None):
 if md5:assert hashlib.md5(b).hexdigest()==md5
 f=d/pathlib.Path(k).name;f.write_bytes(b);return {'name':f.name,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def job(k):
 d=P/k;d.mkdir(exist_ok=True);r={'files':[]}
 try:
  if k=='rodger':
   v=json.loads(get('https://api.figshare.com/v2/articles/14607882'));(d/'metadata.json').write_text(json.dumps(v,indent=2))
   for f in v['files']:
    if f['size']<50_000_000:r['files'].append(save(d,f['name'],get(f.get('downloadUrl') or f['download_url']),f.get('computed_md5')))
  elif k=='glopl':
   # Author's own code repository (public) and version recorded from API.
   repo='idiv-biodiversity/pollen-limitation-data-descriptor';v=json.loads(get('https://api.github.com/repos/'+repo+'/commits/HEAD'));sha=v['sha'];r['commit']=sha
   b=get('https://codeload.github.com/'+repo+'/tar.gz/'+sha)
   with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as t:
    for f in t.getmembers():
     n=pathlib.Path(f.name).name
     if f.isfile() and f.size<30_000_000 and n.lower().endswith(('.csv','.txt','.xlsx','.rdata','.rds','.r','.md')):
      r['files'].append(save(d,n,t.extractfile(f).read()))
  else:
   v=json.loads(get('https://api.figshare.com/v2/articles/27123633'));(d/'metadata.json').write_text(json.dumps(v,indent=2))
   for f in v['files']:
    if f['size']<40_000_000:r['files'].append(save(d,f['name'],get(f.get('downloadUrl') or f['download_url']),f.get('computed_md5')))
 except Exception as e:r['error']=str(e)[:250]
 print(k,[(f['name'],f['bytes']) for f in r['files']],r.get('error'),flush=True);return k,r
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:r=dict(ex.map(job,['rodger','glopl','threatened']))
(P/'receipt.json').write_text(json.dumps(r,indent=2));assert r['rodger']['files']
