"""Acquire two published sequence-bearing Smith & Brown 2018 backbones."""
import urllib.request,json,pathlib,hashlib,time
P=pathlib.Path('v221_trees');P.mkdir(exist_ok=True)
repo='FePhyFoFum/big_seed_plant_trees'
api=f'https://api.github.com/repos/{repo}/releases/tags/v0.1'
def fetch(url):
 req=urllib.request.Request(url,headers={'User-Agent':'island-B-research','Accept':'*/*'})
 with urllib.request.urlopen(req,timeout=120) as f:return f.read(),f.geturl()
try:
 data,_=fetch(api);release=json.loads(data);assets={a['name']:a['browser_download_url'] for a in release['assets']}
except Exception as e: assets={};print('release API',repr(e))
receipt=[]
for name in ['GBOTB.tre','GBMB.tre']:
 urls=[assets.get(name,f'https://github.com/{repo}/releases/download/v0.1/{name}'),f'https://raw.githubusercontent.com/franciscorichter/phylo-datasets/master/plants/{name}']
 for u in urls:
  try:
   b,final=fetch(u)
   if len(b)<500000 or not b.lstrip().startswith(b'(') or not b.rstrip().endswith(b';'):raise ValueError(f'invalid tree: {len(b)}')
   (P/name).write_bytes(b);receipt.append({'name':name,'url':u,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'ok':True});break
  except Exception as e:receipt.append({'name':name,'url':u,'ok':False,'error':repr(e)})
(P/'receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt)
assert (P/'GBOTB.tre').exists(),'primary tree unavailable'
