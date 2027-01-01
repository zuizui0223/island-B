"""Direct individual published supplementary files, with source receipts."""
import pathlib,requests,hashlib,json,concurrent.futures,io,zipfile
P=pathlib.Path('b_v207_extra');P.mkdir(exist_ok=True)
def get(u):
 r=requests.get(u,timeout=(12,35),headers={'User-Agent':'IslandB scholarly covariate reproducibility'});r.raise_for_status();return r
def save(n,b):
 f=P/n;f.write_bytes(b);return dict(name=n,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
def fig():
 r=get('https://api.figshare.com/v2/articles/24448108').json();(P/'figshare_metadata.json').write_text(json.dumps(r))
 f=next(x for x in r['files'] if x['name']=='Island_data.csv')
 u=f.get('downloadUrl') or f.get('download_url') or 'https://api.figshare.com/v2/file/download/'+str(f['id'])
 b=get(u).content;assert len(b)==f['size'];return save(f['name'],b)
def aster(n):
 # exact filename from PMC supplementary XML; individual original from publisher
 name=f'41467_2024_51556_MOESM{n}_ESM.xlsx'
 root='https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41467-024-51556-7/MediaObjects/'
 urls=[root+name,'https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-024-51556-7/MediaObjects/'+name,'https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11343744/bin/'+name]
 errors=[]
 for u in urls:
  try:
   b=get(u).content
   # require original valid OOXML rather than web interstitial
   with zipfile.ZipFile(io.BytesIO(b)) as z:assert 'xl/workbook.xml' in z.namelist()
   return {**save(name,b),'url':u,'errors':errors}
  except Exception as e:errors.append(str(e)[:300])
 return {'name':name,'errors':errors}
def safe(f):
 try:return f()
 except Exception as e:return {'error':str(e)[:350]}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:r=dict(zip(['figshare','aster_data1','aster_data3'],pool.map(safe,[fig,lambda:aster(4),lambda:aster(6)])))
(P/'receipt.json').write_text(json.dumps(r,indent=2));print(r)
