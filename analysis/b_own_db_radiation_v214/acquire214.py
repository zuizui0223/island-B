"""Public original data retrieval: no user uploads or private ledger identifiers.
Inspect archive/checksum before recording successes; attempts kept separately."""
import requests, pathlib, json, hashlib, zipfile, io, re, concurrent.futures
from urllib.parse import quote,urljoin
P=pathlib.Path('b_v214_sources');P.mkdir(exist_ok=True)
def get(url,timeout=90):
 r=requests.get(url,timeout=(15,timeout),headers={'User-Agent':'IslandB ecological public data retrieval'});r.raise_for_status();return r
def save(d,name,r,md5=None):
 b=r.content;assert len(b)>20
 if name.endswith(('.zip','.xlsx')):assert zipfile.is_zipfile(io.BytesIO(b))
 if md5:assert hashlib.md5(b).hexdigest()==md5
 (d/name).write_bytes(b);return dict(name=name,bytes=len(b),md5=hashlib.md5(b).hexdigest(),sha256=hashlib.sha256(b).hexdigest(),url=r.url)
def zen(d,id):
 r=get(f'https://zenodo.org/api/records/{id}');q=r.json();out=[save(d,'metadata.json',r)]
 for f in q.get('files',[]):
  if f['size']>100_000_000:continue
  if not f['key'].lower().endswith(('.csv','.tsv','.xlsx','.xls','.zip','.json','.txt','.pdf','.docx')):continue
  out.append(save(d,pathlib.Path(f['key']).name,get(f['links']['self']),f['checksum'].split(':')[-1]))
 assert len(out)>1;return out
def dryad(d,doi):
 # Dataset endpoint accepts DOI including encoded slash; follow actual links.
 errors=[]
 for token in [quote('doi:'+doi,safe=''), 'doi:'+quote(doi,safe=''), 'doi:'+doi, quote('doi:'+doi,safe=':')]:
  try:
   r=get('https://datadryad.org/api/v2/datasets/'+token);q=r.json()
   h=q['_links']['stash:version']['href'];f=get(urljoin(r.url,h.rstrip('/')+'/files'));out=[save(d,'metadata.json',r),save(d,'files.json',f)]
   for z in f.json()['_embedded']['stash:files']:
    if z.get('size',0)>50_000_000:continue
    link=z['_links']['stash:download']['href'];out.append(save(d,pathlib.Path(z['path']).name,get(urljoin(f.url,link))))
   assert len(out)>2;return out
  except Exception as e:errors.append(str(e)[:140])
 raise RuntimeError('; '.join(errors))
def pmc(d,pmcid):
 r=get('https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix='+pmcid)
 import xml.etree.ElementTree as ET
 out=[save(d,'listing.xml',r)]
 for e in ET.fromstring(r.content).findall('.//{*}Contents'):
  k=e.find('{*}Key').text;size=int(e.find('{*}Size').text)
  if size<40_000_000 and k.lower().endswith(('.xlsx','.xls','.csv','.tsv','.zip','.xml','.pdf','.docx','.txt')):
   try:out.append(save(d,k.replace('/','_'),get('https://pmc-oa-opendata.s3.amazonaws.com/'+k)))
   except Exception:pass
 assert len(out)>1;return out
def epmc(d,pmcid):
 r=get('https://www.ebi.ac.uk/europepmc/webservices/rest/'+pmcid+'/fullTextXML');assert '<article' in r.text[:2000];return [save(d,'fulltext.xml',r)]
def direct(d,urls):
 out=[]
 for name,url in urls:
  try:out.append(save(d,name,get(url)))
  except Exception as e:out.append(dict(name=name,error=str(e)[:300]))
 assert any(x.get('bytes') for x in out);return out
S={'ogasawara2026':lambda d:zen(d,19221853),
   'hawaii2021zen':lambda d:zen(d,5387372),
   'hawaii2019':lambda d:dryad(d,'10.5061/dryad.tm575v4'),
   'hawaii2021':lambda d:dryad(d,'10.5061/dryad.02v6wwq40'),
   'coral2025':lambda d:dryad(d,'10.5061/dryad.t76hdr8bj'),
   'aride2026':lambda d:dryad(d,'10.5061/dryad.44j0zpcww'),
   'brood2019':lambda d:dryad(d,'10.5061/dryad.1224pr2'),
   'galapagos2012':lambda d:pmc(d,'PMC3489146'),
   'ogasawara2006':lambda d:pmc(d,'PMC2803473'),
   'amami2026_woL':lambda d:zen(d,21938231),
   'tropical2026':lambda d:direct(d,[('data_share.html','https://figshare.com/s/0b1bf854281c21f25a17'),('source.zip','https://figshare.com/ndownloader/files/63043747')]),
   'abe2006xml':lambda d:epmc(d,'PMC2803473'),
   'galapagos2012xml':lambda d:epmc(d,'PMC3489146'),
   'hawaii2019zen':lambda d:zen(d,4949246),
   'galapagos_ants':lambda d:direct(d,[('source.zip','https://codeload.github.com/aemieles/Neglected-floral-visitors-in-the-Galapagos-islands/zip/refs/heads/main')]),
   }
def one(item):
 k,f=item;d=P/k;d.mkdir(exist_ok=True)
 try:return k,dict(ok=True,files=f(d))
 except Exception as e:return k,dict(ok=False,error=str(e)[:1000])
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as e:rec=dict(e.map(one,S.items()))
(P/'receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2));assert rec['ogasawara2026']['ok']
