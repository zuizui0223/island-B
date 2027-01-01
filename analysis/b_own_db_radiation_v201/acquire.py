"""Public exact-source acquisition. No private DB rows sent to Actions."""
import pathlib,json,requests,hashlib,concurrent.futures
P=pathlib.Path('b_v201_sources');P.mkdir(exist_ok=True)
def get(url,**kwargs):
 r=requests.get(url,timeout=(15,100),headers={'User-Agent':'IslandB reproducible ecology data'},**kwargs);r.raise_for_status();return r
def save(d,name,b,sz=None,md=None):
 if sz is not None:assert len(b)==sz
 if md:assert hashlib.md5(b).hexdigest()==md
 p=d/pathlib.Path(name).name;p.write_bytes(b);return dict(name=p.name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
def zenodo(d,id):
 v=get('https://zenodo.org/api/records/'+str(id)).json();(d/'metadata.json').write_text(json.dumps(v,indent=2));a=[]
 for f in v.get('files',[]):
  if f['size']>50_000_000:continue
  try:
   b=get(f['links']['self']).content;h,ex=f['checksum'].split(':');assert hashlib.new(h,b).hexdigest()==ex;a.append(save(d,f['key'],b,f['size']))
  except Exception as e:a.append(dict(name=f['key'],error=str(e)[:180]))
 return dict(doi=v.get('doi'),title=v['metadata']['title'],files=a)
def mirror(d,doi):
 a=get('https://zenodo.org/api/records',params={'q':'doi:"'+doi+'"','size':10}).json()['hits']['hits'];exact=[x for x in a if x.get('doi','').lower()==doi.lower()]
 (d/'query.json').write_text(json.dumps([dict(id=x['id'],doi=x.get('doi'),title=x['metadata']['title']) for x in a],indent=2))
 if len(exact)!=1:return dict(doi=doi,files=[],status='no unique exact open mirror')
 return zenodo(d,exact[0]['id'])
def figshare(d,id):
 v=get('https://api.figshare.com/v2/articles/'+str(id)).json();(d/'metadata.json').write_text(json.dumps(v,indent=2));a=[]
 for f in v['files']:
  if f['size']>50_000_000:continue
  try:a.append(save(d,f['name'],get((f.get('download_url') or f['downloadUrl'])).content,f['size'],f.get('supplied_md5') or f.get('computed_md5')))
  except Exception as e:a.append(dict(name=f['name'],error=str(e)[:180]))
 return dict(doi=v.get('doi'),title=v.get('title'),files=a)
def envidat(d,id):
 v=get('https://www.envidat.ch/api/3/action/package_show',params={'id':id}).json()['result'];(d/'metadata.json').write_text(json.dumps(v,indent=2));a=[]
 for f in v['resources']:
  if not any(k in (f.get('name','')+' '+f.get('url','')).lower() for k in ['trait','zip','data']):continue
  if f.get('size') and f['size']>80_000_000:continue
  try:a.append(save(d,f.get('name') or f['url'].split('/')[-1],get(f['url']).content))
  except Exception as e:a.append(dict(name=f.get('name'),error=str(e)[:180]))
 return dict(title=v.get('title'),files=a)
S={'hawkmoths_S2':(figshare,31343848),'hawkmoths_S3':(figshare,31343857),'moths':(mirror,'10.5061/dryad.gxd2547xh'),'brood_pollination':(mirror,'10.5061/dryad.1224pr2'),'china_islands':(mirror,'10.5061/dryad.t76hdr8bj'),'san_clemente':(mirror,'10.5061/dryad.k3j9kd5pf'),'tropical_island':(mirror,'10.5061/dryad.44j0zpcww'),'bee_flies':(mirror,'10.5061/dryad.qbzkh18sq'),'new_eu_traits':(zenodo,18032357),'zurich':(envidat,'comprehensive-dataset-of-pollinator-diversity-and-visitation-rates-with-individu'),'nz_museum':(zenodo,11694302)}
def job(kv):
 k,(f,a)=kv;d=P/k;d.mkdir(exist_ok=True)
 try:r=f(d,a)
 except Exception as e:r=dict(files=[],error=str(e)[:250])
 print(k,r.get('status'),r.get('error'),[(f.get('name'),f.get('bytes'),f.get('error')) for f in r['files']],flush=True);return k,r
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as e:r=dict(e.map(job,S.items()))
(P/'receipt.json').write_text(json.dumps(r,indent=2));assert any('sha256' in f for x in r.values() for f in x['files'])
