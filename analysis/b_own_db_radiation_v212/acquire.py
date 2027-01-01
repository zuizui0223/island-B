"""Public source retrieval; retain original archives and provenance, no private input."""
import pathlib,requests,json,hashlib,concurrent.futures,zipfile,io,tarfile,xml.etree.ElementTree as ET
P=pathlib.Path('b_v212_sources');P.mkdir(exist_ok=True)
def get(url):
 r=requests.get(url,timeout=(12,60),headers={'User-Agent':'IslandB ecological research data retrieval'});r.raise_for_status();return r
def save(d,n,r):
 b=r.content
 assert len(b)>30
 if n.endswith(('.zip','.xlsx')):assert zipfile.is_zipfile(io.BytesIO(b))
 if n.endswith('.pdf'):assert b.startswith(b'%PDF')
 if n.endswith('.tar.gz'):assert b.startswith(b'\x1f\x8b')
 (d/n).write_bytes(b);return dict(name=n,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),url=r.url)
def oa(d,pmc):
 x=get('https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id='+pmc)
 r=[save(d,'oa.xml',x)]
 root=ET.fromstring(x.content)
 for el in root.findall('.//link'):
  u=el.get('href','')
  if el.get('format')=='tgz':
   u=u.replace('ftp://','https://')
   try:r.append(save(d,'oa.tar.gz',get(u)))
   except Exception as e:
    # PMC hosted open access packages may also be served by the public NCBI bucket.
    r.append(save(d,'oa.tar.gz',get('https://pmc-oa-opendata.s3.amazonaws.com/'+u.split('/pub/pmc/')[-1])))
 return r
def pmcs(d,pmc):
 # PMC S3 versioned open-access object listing; exact object keys, not guessed filenames.
 x=get('https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix='+pmc)
 r=[save(d,'listing.xml',x)]
 for e in ET.fromstring(x.content).findall('.//{*}Contents'):
  key=e.find('{*}Key').text
  size=int(e.find('{*}Size').text)
  if size<35_000_000 and key.lower().endswith(('.xlsx','.xls','.csv','.tsv','.zip','.xml','.pdf','.docx')):
   try:r.append(save(d,key.replace('/','_'),get('https://pmc-oa-opendata.s3.amazonaws.com/'+key)))
   except Exception:pass
 return r
def ipt(d):
 r=[]
 for n,url in [('gbif_dataset.json','https://api.gbif.org/v1/dataset/db765f95-20f4-49ef-8fe4-b57228200a2e'),('dwca.zip','https://ipt.gbif.pt/ipt/archive.do?r=pollinators_terceira'),('gbif_occurrences.json','https://api.gbif.org/v1/occurrence/search?datasetKey=db765f95-20f4-49ef-8fe4-b57228200a2e&limit=300')]:
  try:r.append(save(d,n,get(url)))
  except Exception as e:r.append(dict(name=n,error=str(e)[:300]))
 return r
def one(k,f):
 d=P/k;d.mkdir(exist_ok=True)
 try:return k,{'files':f(d),'ok':True}
 except Exception as e:return k,{'error':str(e)[:500],'ok':False}
S={'terceira_ipt':ipt,
   'terceira_forest_oa':lambda d:oa(d,'PMC11765644'),
   'terceira_forest_s3':lambda d:pmcs(d,'PMC11765644'),
   'terceira_land_supp':lambda d:[save(d,'supp.zip',get('https://www.mdpi.com/2073-445X/14/10/2029/s1'))],
   'raz2016_oa':lambda d:oa(d,'PMC5095580'),
   'raz2016_s3':lambda d:pmcs(d,'PMC5095580'),
   'swpac2025_oa':lambda d:oa(d,'PMC12445859'),
   'swpac2025_s3':lambda d:pmcs(d,'PMC12445859')}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:r=dict(ex.map(lambda z:one(*z),S.items()))
(P/'receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2));assert any(x['ok'] for x in r.values())
