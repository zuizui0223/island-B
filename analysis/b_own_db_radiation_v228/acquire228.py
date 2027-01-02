"""Public original interaction archives: do not treat downloaded metadata as edges."""
from pathlib import Path
import requests,json,hashlib,concurrent.futures
P=Path('b_v228_public');P.mkdir(exist_ok=True)
U={
 'canary_repo':'https://api.github.com/repos/Ecological-Complexity-Lab/spatial_modularity_in_the_canary_islands/zipball',
 'galapagos_five_islands':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3619457/supplementaryFiles',
 'galapagos_double_mutualism':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5758524/supplementaryFiles',
 'galapagos_birds':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4522039/supplementaryFiles',
 'hawaii_zenodo':'https://zenodo.org/api/records/5387372',
 'polynesia_zenodo':'https://zenodo.org/api/records?q=doi%3A%2210.5061%2Fdryad.1224pr2%22&size=10',
 'galapagos_nature_xlsx':'https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41598-017-17592-8/MediaObjects/41598_2017_17592_MOESM3_ESM.xlsx',
}
def get(k,u):
 try:
  with requests.get(u,timeout=(20,65)) as r:
   r.raise_for_status();b=r.content
   if len(b)>80_000_000:raise ValueError('size exceeds cap')
   if b[:2]==b'PK':ext='.zip'
   elif 'json' in r.headers.get('Content-Type',''):ext='.json'
   else:ext='.bin'
   f=P/(k+ext);f.write_bytes(b)
   return dict(key=k,url=u,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),file=f.name)
 except Exception as e:return dict(key=k,url=u,error=str(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:r=list(ex.map(lambda x:get(*x),U.items()))
for k in ['hawaii_zenodo','polynesia_zenodo']:
 f=P/(k+'.json')
 if not f.exists():continue
 m=json.loads(f.read_text());records=[m] if 'files' in m else m.get('hits',{}).get('hits',[])
 for rec in records:
  for t in rec.get('files',[]):
   if t.get('size',0)<40_000_000:
    r.append(get(k+'_'+str(rec.get('id'))+'_'+t['key'].replace('/','_'),t['links']['self']))
(P/'receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
