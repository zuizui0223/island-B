"""Acquire published AVONET and global bee/hoverfly original trait data, public only."""
from pathlib import Path
import requests,json,hashlib
P=Path('b_v226_traits');P.mkdir(exist_ok=True)
def fetch(url,output):
 r=requests.get(url,timeout=120);r.raise_for_status();p=P/output;p.write_bytes(r.content)
 return {'url':r.url,'sha256':hashlib.sha256(r.content).hexdigest(),'bytes':len(r.content)}
receipt={}
try:
 receipt['metadata']=fetch('https://api.figshare.com/v2/articles/16586228','avonet_metadata.json')
 m=json.loads((P/'avonet_metadata.json').read_text());print([(f['id'],f['name'],f['size']) for f in m['files']],flush=True)
 for f in m['files']:
  if ('dataset 1' in f['name'].lower().replace('_',' ') or 'suplementary dataset 1' in f['name'].lower()) and f['size']<100_000_000:
   receipt['avonet']=fetch(f['download_url'],f['name']);break
 if 'avonet' not in receipt:
  receipt['avonet']=fetch('https://figshare.com/ndownloader/files/34480865','AVONET_source.xlsx')
except Exception as e:receipt['avonet_error']=str(e)
try:
 receipt['pollimetry_metadata']=fetch('https://zenodo.org/api/records/1313905','pollimetry_metadata.json')
 m=json.loads((P/'pollimetry_metadata.json').read_text());print([(f['key'],f['size']) for f in m['files']],flush=True)
 for f in m['files']:
  if f['size']<60_000_000:
   receipt['pollimetry/'+f['key']]=fetch(f['links']['self'],f['key'].replace('/','_'))
except Exception as e:receipt['pollimetry_error']=str(e)
(P/'receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
assert 'avonet' in receipt or any(k.startswith('pollimetry/') for k in receipt)
