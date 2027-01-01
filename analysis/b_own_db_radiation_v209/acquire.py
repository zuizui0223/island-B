"""Acquire documented public field network and explicit observation-field catalogue.
No owner inputs, no cross-island inference from plant ranges."""
import pathlib,json,hashlib,requests,zipfile,io,concurrent.futures
P=pathlib.Path('b_v209_sources');P.mkdir(exist_ok=True)
def get(url,params=None):
 r=requests.get(url,params=params,timeout=(12,45),headers={'User-Agent':'IslandB public ecological source acquisition'});r.raise_for_status();return r
def save(name,r):
 b=r.content;assert len(b)>50
 if name.endswith('.zip'):
  with zipfile.ZipFile(io.BytesIO(b)) as z:assert not z.testzip()
 (P/name).write_bytes(b);return dict(file=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),url=r.url)
def repo():
 j=get('https://api.github.com/repos/shparejo/Observed-vs-EnhancedNET').json()
 return save('multilayer.zip',get('https://api.github.com/repos/shparejo/Observed-vs-EnhancedNET/zipball/'+j['default_branch']))
def fields(q):
 return save('inat_fields_'+q+'.json',get('https://api.inaturalist.org/v1/observation_fields',{'q':q,'per_page':50}))
tasks={'multilayer':repo,'flower':lambda:fields('flower'),'pollinat':lambda:fields('pollinat')}
def safe(k):
 try:return k,tasks[k]()
 except Exception as e:return k,{'error':str(e)[:500]}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:res=dict(ex.map(safe,tasks))
(P/'receipt.json').write_text(json.dumps(res,indent=2));print(res)
