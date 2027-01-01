"""Public, individually identified source data. No owner rows/credentials."""
import pathlib,json,requests,hashlib,zipfile,concurrent.futures
P=pathlib.Path('b_v202_sources');P.mkdir(exist_ok=True)
def get(u,**kw):
 r=requests.get(u,timeout=(15,70),headers={'User-Agent':'IslandB reproducible ecology data'},**kw);r.raise_for_status();return r
def save(d,name,b,sz=None,md=None):
 if sz is not None:assert len(b)==sz
 if md:assert hashlib.md5(b).hexdigest()==md
 p=d/pathlib.Path(name).name;p.write_bytes(b)
 if p.suffix=='.xlsx':assert zipfile.is_zipfile(p)
 return dict(name=p.name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
def zenodo(d,id):
 v=get('https://zenodo.org/api/records/'+str(id)).json();(d/'metadata.json').write_text(json.dumps(v,indent=2));a=[]
 for f in v['files']:
  if f['size']>50_000_000:continue
  try:
   b=get(f['links']['self']).content;h,ex=f['checksum'].split(':');assert hashlib.new(h,b).hexdigest()==ex;a.append(save(d,f['key'],b,f['size']))
  except Exception as e:a.append(dict(name=f['key'],error=str(e)[:160]))
 return dict(doi=v['doi'],title=v['metadata']['title'],files=a)
def plos(d,doi):
 url='https://journals.plos.org/plosone/article/file'
 b=get(url,params={'id':doi,'type':'supplementary'}).content
 return dict(doi=doi,files=[save(d,'source.xlsx',b)])
def dryad(d,doi):
 from urllib.parse import quote
 r=get('https://datadryad.org/api/v2/datasets/'+quote('doi:'+doi,safe='')).json()
 (d/'metadata.json').write_text(json.dumps(r,indent=2))
 # Public API documented download; do not bypass an authentication/access denial.
 u=r.get('_links',{}).get('stash:download',{}).get('href')
 if not u:return dict(doi=doi,files=[],status='no public download link')
 if u.startswith('/'):u='https://datadryad.org'+u
 response=get(u);b=response.content
 return dict(doi=doi,files=[save(d,'source.zip',b)])
def pdf(d,url):
 b=get(url).content;assert b[:4]==b'%PDF'
 return dict(url=url,files=[save(d,'article.pdf',b)])
S={'hawaii_2019':(zenodo,4949246),'network_resilience':(zenodo,5008853),'balearic_2026':(zenodo,24088611),'ogasawara_2024':(pdf,'https://tokyo-metro-u.repo.nii.ac.jp/record/2000627/files/20002-047-003.pdf'),'ogasawara' :(zenodo,19221853),'cariveau':(plos,'10.1371/journal.pone.0151482.s003'),'melin':(plos,'10.1371/journal.pone.0217839.s005'),'aride':(dryad,'10.5061/dryad.44j0zpcww'),'san_clemente':(dryad,'10.5061/dryad.k3j9kd5pf'),'china':(dryad,'10.5061/dryad.t76hdr8bj')}
def job(kv):
 k,(fn,x)=kv;d=P/k;d.mkdir(exist_ok=True)
 try:r=fn(d,x)
 except Exception as e:r=dict(files=[],error=str(e)[:250])
 print(k,r.get('error'),r.get('status'),r['files'],flush=True);return k,r
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as e:r=dict(e.map(job,S.items()))
(P/'receipt.json').write_text(json.dumps(r,indent=2))
assert any('sha256' in f for x in r.values() for f in x['files'])
