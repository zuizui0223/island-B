"""Retrieve public network and quantitative breeding/symmetry sources."""
import pathlib,hashlib,json,io,tarfile,concurrent.futures
import requests
from urllib.parse import urljoin
P=pathlib.Path('b_v198_sources');P.mkdir(exist_ok=True)
def get(u):
 r=requests.get(u,timeout=(15,90),headers={'User-Agent':'IslandB research data acquisition'});r.raise_for_status();return r.content
def save(d,k,b,md5=None):
 if md5:assert hashlib.md5(b).hexdigest()==md5
 f=d/pathlib.Path(k).name;f.write_bytes(b);return {'name':f.name,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def job(k):
 d=P/k;d.mkdir(exist_ok=True);r={'files':[]}
 try:
  if k=='dore':
   v=json.loads(get('https://zenodo.org/api/records/4300427'));(d/'metadata.json').write_text(json.dumps(v,indent=2))
   for f in v['files']:
    if f['size']<80_000_000:r['files'].append(save(d,f['key'],get(f['links']['self']),f['checksum'].split(':')[1]))
  elif k=='bsdb':
   repo='dirtyplants/BSdb';v=json.loads(get('https://api.github.com/repos/'+repo+'/commits/HEAD'));sha=v['sha'];r['commit']=sha
   b=get('https://codeload.github.com/'+repo+'/tar.gz/'+sha)
   with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as t:
    for f in t.getmembers():
     n=pathlib.Path(f.name).name
     if f.isfile() and f.size<60_000_000 and n.lower().endswith(('.csv','.txt','.xlsx','.rdata','.rds','.r','.md','.tsv','.pdf')):
      r['files'].append(save(d,n,t.extractfile(f).read()))
  elif k=='iwdb':
   from bs4 import BeautifulSoup
   from urllib.parse import urlparse
   page='https://www.ecologia.ib.usp.br/iwdb/html/kaiser-bunbury_et_al_2017.html';html=get(page);(d/'source.html').write_bytes(html)
   for a in BeautifulSoup(html,'html.parser').find_all('a',href=True):
    u=urljoin(page,a['href'])
    if urlparse(u).path.lower().endswith(('.xlsx','.xls','.zip','.csv','.txt')):r['files'].append(save(d,urlparse(u).path.rsplit('/',1)[-1],get(u)))
  elif k=='hembry':
   # Only public API responses; do not bypass protected downloads.
   from urllib.parse import quote
   doi='10.5061/dryad.1224pr2';v=json.loads(get('https://datadryad.org/api/v2/datasets/'+quote('doi:'+doi,safe='')))
   (d/'metadata.json').write_text(json.dumps(v,indent=2))
   for a in v.get('_links',{}).values():
    if isinstance(a,dict) and 'download' in a.get('href',''):
     try:r['files'].append(save(d,'download.zip',get(urljoin('https://datadryad.org',a['href']))))
     except Exception as e:r['download_error']=str(e)[:200]
 except Exception as e:r['error']=str(e)[:250]
 print(k,[(f['name'],f['bytes']) for f in r['files']],r.get('error'),flush=True);return k,r
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:r=dict(ex.map(job,['dore','bsdb','iwdb','hembry']))
(P/'receipt.json').write_text(json.dumps(r,indent=2));assert r['dore']['files'] or r['bsdb']['files']
