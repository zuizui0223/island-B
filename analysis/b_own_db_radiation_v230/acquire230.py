"""Public original trait measurements; movement estimates based on allometry are not direct movement."""
from pathlib import Path
import requests,json,hashlib,concurrent.futures,re
P=Path('b_v230_public');P.mkdir(exist_ok=True)
S={
 'bee_movement':('figshare','18857654'),
 'butterfly_wing':('figshare','19874602'),
 'brazil_bee':('figshare','7100525'),
 'eupolltrait':('zenodo','18032357'),
 'butterfly_disperse':('dryad','10.5061/dryad.n8pk0p30x'),
 'moth_morph':('dryad','10.5061/dryad.gxd2547xh'),
 'keasar':('mendeley','3jv3h7c3bh'),
}
def get(u):
 x=requests.get(u,timeout=(15,60));x.raise_for_status();return x
def safe(n):return re.sub(r'[^A-Za-z0-9._-]','_',n)
def work(k,typ,id):
 rec=[]
 def save(name,u,maxmb=70):
  try:
   with requests.get(u,timeout=(15,75),stream=True) as r:
    r.raise_for_status();size=int(r.headers.get('Content-Length',0))
    if size>maxmb*1000000:raise ValueError('size cap')
    b=bytearray()
    for chunk in r.iter_content(1024*1024):
     b.extend(chunk)
     if len(b)>maxmb*1000000:raise ValueError('size cap')
   f=P/(k+'__'+safe(name));f.write_bytes(b);rec.append(dict(key=k,file=f.name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),url=u))
  except Exception as e:rec.append(dict(key=k,file=name,error=str(e)))
 try:
  if typ=='figshare':
   u=f'https://api.figshare.com/v2/articles/{id}';m=get(u).json();files=[(x['name'],x['download_url'],x['size']) for x in m['files']]
  elif typ=='zenodo':
   u=f'https://zenodo.org/api/records/{id}';m=get(u).json();files=[(x['key'],x['links']['self'],x['size']) for x in m['files']]
  elif typ=='dryad':
   u='https://zenodo.org/api/records?q=doi%3A%22'+id.replace('/','%2F')+'%22&size=10';m=get(u).json();files=[(f['key'],f['links']['self'],f['size']) for v in m.get('hits',{}).get('hits',[]) for f in v.get('files',[])]
  else:
   u=f'https://data.mendeley.com/public-api/datasets/{id}/files?version=1';m=get(u).json();files=[(x['filename'],x['content_details']['download_url'],x.get('size',0)) for x in m if 'content_details' in x]
  (P/(k+'__metadata.json')).write_text(json.dumps(m,indent=2))
  for n,v,s in files:
   if s<70_000_000 and not re.search(r'\.pdf$|\.png$|\.jpg$|\.tif$|\.html$',n,re.I):
    save(n,v)
 except Exception as e:rec.append(dict(key=k,error=str(e)))
 return rec
with concurrent.futures.ThreadPoolExecutor(max_workers=7) as e:r=sum(e.map(lambda a:work(a[0],*a[1]),S.items()),[])
(P/'receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
