"""Open mirrors / explicit public author repositories for additional traits."""
import pathlib,json,requests,hashlib,concurrent.futures
P=pathlib.Path('b_v200_extra');P.mkdir(exist_ok=True)
def get(u):
 r=requests.get(u,timeout=(15,90),headers={'User-Agent':'IslandB reproducible ecology data'});r.raise_for_status();return r.content
def save(d,name,b):
 p=d/pathlib.Path(name).name;p.write_bytes(b);return dict(name=p.name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
def zenodo(d,id):
 v=json.loads(get('https://zenodo.org/api/records/'+id));(d/'metadata.json').write_text(json.dumps(v,indent=2));a=[]
 for f in v.get('files',[]):
  if f['size']>75_000_000:continue
  try:
   b=get(f['links']['self']);h,ex=f['checksum'].split(':');assert len(b)==f['size'] and hashlib.new(h,b).hexdigest()==ex;a.append(save(d,f['key'],b))
  except Exception as e:a.append(dict(name=f['key'],error=str(e)[:150]))
 return dict(doi=v.get('doi'),title=v['metadata']['title'],files=a)
def mirror(d,doi):
 v=requests.get('https://zenodo.org/api/records',params={'q':'doi:"'+doi+'"','size':10},timeout=(15,60));v.raise_for_status();a=v.json()['hits']['hits']
 exact=[x for x in a if x.get('doi','').lower()==doi.lower()]
 (d/'query.json').write_text(json.dumps([dict(id=x['id'],doi=x.get('doi'),title=x['metadata']['title']) for x in a],indent=2))
 if len(exact)!=1:return dict(doi=doi,files=[],status='no unique exact public mirror')
 return zenodo(d,str(exact[0]['id']))
def avonet(d):
 v=json.loads(get('https://api.figshare.com/v2/articles/16586228/versions/2'));(d/'metadata.json').write_text(json.dumps(v,indent=2));a=[]
 for f in v['files']:
  if f['size']>35_000_000 or not any(k in f['name'].lower() for k in ['avonet','species','trait']):continue
  try:
   b=get(f['downloadUrl']);assert len(b)==f['size'];md=f.get('supplied_md5') or f.get('computed_md5');assert not md or hashlib.md5(b).hexdigest()==md
   a.append(save(d,f['name'],b))
  except Exception as e:a.append(dict(name=f['name'],error=str(e)[:150]))
 return dict(doi=v.get('doi'),files=a)
S={'flores_raw':(zenodo,'6963646'),'canary_mirror':(mirror,'10.5061/dryad.wdbrv15r1'),'hummingbird_mirror':(mirror,'10.5061/dryad.rr4xgxd7n'),'avonet':(lambda d,_:avonet(d),''),'hummingbird_traits':(zenodo,'15180374')}
def job(kv):
 k,(f,a)=kv;d=P/k;d.mkdir(exist_ok=True)
 try:r=f(d,a)
 except Exception as e:r=dict(files=[],error=str(e)[:250])
 print(k,r.get('status'),r.get('error'),[(f.get('name'),f.get('bytes'),f.get('error')) for f in r['files']],flush=True);return k,r
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as e:r=dict(e.map(job,S.items()))
(P/'receipt.json').write_text(json.dumps(r,indent=2));assert any('sha256' in f for x in r.values() for f in x['files'])
