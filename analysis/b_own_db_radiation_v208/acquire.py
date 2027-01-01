"""Acquire publicly reachable original field observation sources; validate formats.
No source is accepted solely on metadata or a reported link total."""
import pathlib,requests,hashlib,json,concurrent.futures,io,zipfile
P=pathlib.Path('b_v208_sources');P.mkdir(exist_ok=True)
def get(url):
 r=requests.get(url,timeout=(12,45),headers={'User-Agent':'IslandB scholarly source acquisition'});r.raise_for_status();return r
def save(name,r):
 b=r.content; assert len(b)>100
 if name.endswith('.pdf'):assert b.startswith(b'%PDF')
 if name.endswith('.zip'):
  with zipfile.ZipFile(io.BytesIO(b)) as z:assert not z.testzip()
 f=P/name;f.write_bytes(b);return dict(file=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),url=r.url)
def dryad():
 doi='10.5061/dryad.44j0zpcww'; r=get('https://datadryad.org/api/v2/datasets/doi:'+doi)
 d=r.json();(P/'costa_metadata.json').write_text(json.dumps(d))
 v=d['_links']['stash:version']['href']; r=get('https://datadryad.org'+v if v.startswith('/') else v);d=r.json()
 url=d['_links']['stash:download']['href']
 return save('costa.zip',get('https://datadryad.org'+url if url.startswith('/') else url))
def safe(task):
 k,url=task
 try:
  if k=='costa.zip':return k,dryad()
  return k,save(k,get(url))
 except Exception as e:return k,{'error':str(e)[:500],'url':url}
tasks=[('madeira.pdf','https://publications.cm-funchal.pt/xmlui/bitstream/handle/100/1694/Bolmmf-2019-art354.pdf?isAllowed=y&sequence=1'),('porto_santo.pdf','https://cdn.website-editor.net/604467d19c65496b888b0ecc9a26a21a/files/uploaded/134_Kratochwil.pdf'),('gesneriaceae.pdf','https://gesneriads.info/wp-content/uploads/2019/10/Laurence-Skog-2015-Marten-Rodriguez-et-al.-JE.pdf'),('costa.zip','https://doi.org/10.5061/dryad.44j0zpcww')]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e:res=dict(e.map(safe,tasks))
(P/'receipt.json').write_text(json.dumps(res,indent=2));print(res)
