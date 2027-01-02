"""Acquire two published sequence-bearing Smith & Brown 2018 backbones."""
import functools,urllib.request,json,pathlib,hashlib,time,gzip,zipfile,io,re,tarfile
P=pathlib.Path('v221_trees');P.mkdir(exist_ok=True)
repo='FePhyFoFum/big_seed_plant_trees'
api=f'https://api.github.com/repos/{repo}/releases/tags/v0.1'
@functools.lru_cache(maxsize=4)
def fetch(url):
 req=urllib.request.Request(url,headers={'User-Agent':'island-B-research','Accept':'*/*'})
 with urllib.request.urlopen(req,timeout=120) as f:return f.read(),f.geturl()
try:
 data,_=fetch(api);release=json.loads(data);assets={a['name']:a['browser_download_url'] for a in release['assets']};print('release assets',list(assets))
except Exception as e: assets={};print('release API',repr(e))
receipt=[]
for name in ['GBOTB.tre','GBMB.tre']:
 stem=name.split('.')[0];urls=[u for n,u in assets.items() if stem.lower() in n.lower() or n.lower()=='v0.1.zip'] + [f'https://raw.githubusercontent.com/franciscorichter/phylo-datasets/{br}/plants/{name}' for br in ['main','master']]+[f'https://github.com/{repo}/releases/download/v0.1/{name}.gz',f'https://github.com/{repo}/releases/download/v0.1/{name}.zip']
 for u in urls:
  try:
   b,final=fetch(u)
   if b[:2]==b'\x1f\x8b':b=gzip.decompress(b)
   elif b[:2]==b'PK':
    with zipfile.ZipFile(io.BytesIO(b)) as z:
     opts=[x for x in z.namelist() if stem.lower() in x.lower() and not x.endswith('/')];b=z.read(max(opts,key=lambda x:z.getinfo(x).file_size))
   if b[257:262]==b'ustar':
    with tarfile.open(fileobj=io.BytesIO(b)) as z:
     opts=[x for x in z.getmembers() if stem.lower() in x.name.lower() and x.isfile()];b=z.extractfile(max(opts,key=lambda x:x.size)).read()
   if len(b)<500000 or not b.lstrip().startswith(b'(') or not b.rstrip().endswith(b';'):raise ValueError(f'invalid tree: {len(b)}')
   (P/name).write_bytes(b);receipt.append({'name':name,'url':u,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'ok':True});break
  except Exception as e:receipt.append({'name':name,'url':u,'ok':False,'error':repr(e)})
(P/'receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt)
assert (P/'GBOTB.tre').exists(),'primary tree unavailable'
