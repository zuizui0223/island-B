"""Acquire published experimental data; no owner inputs transmitted."""
import pathlib,requests,json,hashlib,zipfile,io,concurrent.futures
P=pathlib.Path('b_v203_sources');P.mkdir(exist_ok=True)
def get(u):
 r=requests.get(u,timeout=(15,75),headers={'User-Agent':'IslandB scholarly reproducibility'});r.raise_for_status();return r.content
def save(d,n,b):
 p=d/pathlib.Path(n).name;p.write_bytes(b);return dict(name=p.name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
def job(k):
 d=P/k;d.mkdir(exist_ok=True);r={'files':[]}
 try:
  if k in ('razanajatovo2016','galapagos2012'):
   pmc={'razanajatovo2016':'PMC5095580','galapagos2012':'PMC3489146'}[k]
   root='https://www.ebi.ac.uk/europepmc/webservices/rest/'+pmc
   b=get(root+'/fullTextXML');assert b'<article' in b;r['files'].append(save(d,'article.xml',b))
   if k=='razanajatovo2016':
    b=get(root+'/supplementaryFiles');assert zipfile.is_zipfile(io.BytesIO(b))
    with zipfile.ZipFile(io.BytesIO(b)) as z:
     for f in z.infolist():
      if f.filename.lower().endswith(('.xlsx','.xls','.csv','.txt','.pdf','.docx')) and f.file_size<30_000_000:r['files'].append(save(d,f.filename,z.read(f)))
  elif k=='razanajatovo2018':
   from urllib.parse import quote
   doi='10.5061/dryad.89pd54f'
   a=json.loads(get('https://datadryad.org/api/v2/datasets/'+quote('doi:'+doi,safe='')));r['files'].append(save(d,'metadata.json',json.dumps(a).encode()))
   u=a.get('_links',{}).get('stash:download',{}).get('href')
   if u:
    b=get('https://datadryad.org'+u if u.startswith('/') else u);assert zipfile.is_zipfile(io.BytesIO(b));r['files'].append(save(d,'source.zip',b))
 except Exception as e:r['error']=str(e)[:220]
 print(k,r,flush=True);return k,r
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:r=dict(ex.map(job,['razanajatovo2016','galapagos2012','razanajatovo2018']))
(P/'receipt.json').write_text(json.dumps(r,indent=2))
assert any(v['files'] for v in r.values())
