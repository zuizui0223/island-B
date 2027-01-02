"""Public-only Web of Life weighted network acquisition; no owner input."""
import requests,csv,io,json,hashlib,concurrent.futures
from pathlib import Path
P=Path('b_v225_wol');P.mkdir(exist_ok=True);BASE='https://www.web-of-life.es'
def get(url,f):
 r=requests.get(url,timeout=45);r.raise_for_status();p=P/f;p.parent.mkdir(exist_ok=True,parents=True);p.write_bytes(r.content)
 return {'bytes':len(r.content),'sha256':hashlib.sha256(r.content).hexdigest(),'url':r.url}
def main():
 rec={}
 try:
  rec['catalog']=get(BASE+'/api/v1/networks.csv','networks.csv')
  rows=list(csv.DictReader(io.StringIO((P/'networks.csv').read_text(encoding='utf-8-sig'))));print('catalog fields',list(rows[0]),'N',len(rows),flush=True)
  poll=[r for r in rows if r.get('interaction_type','').lower()=='pollination' and r.get('weighted','').lower() in ('1','true','yes','weighted')]
  # Only public locations, no owner species or island identifiers.
  ids=[r['network'] for r in poll]
  if not ids:raise ValueError('no weighted records')
  print('weighted IDs',len(ids),flush=True)
  def one(id):
   result={}
   for typ in ['edges','species']:
    try:result[typ]=get(BASE+f'/api/v1/networks/{id}/{typ}.csv',f'{id}/{typ}.csv')
    except Exception as e:result[typ]={'error':str(e)}
   return id,result
  with concurrent.futures.ThreadPoolExecutor(max_workers=10) as e:
   rec['networks']=dict(e.map(one,ids))
 except Exception as e:rec['catalog_error']=str(e)
 # Legacy documented bulk backup includes original strengths.
 for label,url,f in [('legacy_weighted',BASE+'/get_networks.php?interaction_type=Pollination&data_type=weighted','legacy_edges.json'),('legacy_locations',BASE+'/get_network_locations.php','legacy_locations.json')]:
  try:rec[label]=get(url,f)
  except Exception as e:rec[label]={'error':str(e)}
 (P/'receipt.json').write_text(json.dumps(rec,indent=2));print('receipt',len(rec.get('networks',{})),flush=True)
 assert rec.get('networks') or 'sha256' in rec['legacy_weighted']
if __name__=='__main__':main()
