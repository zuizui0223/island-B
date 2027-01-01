"""Acquire published geographical origin metadata, not published richness outcomes."""
import requests,pathlib,json,hashlib,concurrent.futures,re
P=pathlib.Path('b_v207_sources');P.mkdir(exist_ok=True)
def get(u):
 r=requests.get(u,timeout=(15,80),headers={'User-Agent':'IslandB reproducible geography metadata'});r.raise_for_status();return r
def write(p,b):
 p.parent.mkdir(exist_ok=True,parents=True);p.write_bytes(b);return dict(path=str(p.relative_to(P)),bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
def repo(repo,tag):
 base=f'https://api.github.com/repos/{repo}'; meta=get(base).json();branch=meta['default_branch'];ref=get(base+'/commits/'+branch).json()['sha'];tree=get(base+'/git/trees/'+ref+'?recursive=1').json();assert not tree.get('truncated')
 files=[];result={'repository':repo,'commit':ref,'inventory':[(f['path'],f.get('size',0)) for f in tree['tree'] if f['type']=='blob'],'files':files}
 for f in tree['tree']:
  name=f['path'];size=f.get('size',0)
  if f['type']!='blob' or size>25_000_000:continue
  if not re.search(r'\.(csv|xlsx|tsv|txt|rda|rds|rdata|md)$',name,re.I):continue
  if tag=='SAR' and not (name.lower().startswith('data/') or name.lower().endswith('readme.md')):continue
  if tag=='Asteraceae' and not re.search(r'island|geolog|env|data|readme|model',name,re.I):continue
  if tag=='Asteraceae' and re.search(r'checklist|phylog|tree|species_list',name,re.I):continue
  try:
   from urllib.parse import quote
   u=f'https://raw.githubusercontent.com/{repo}/{ref}/'+quote(name)
   b=get(u).content;assert len(b)==size
   files.append(write(P/tag/name,b))
  except Exception as e:files.append(dict(path=name,error=str(e)[:180]))
 return result
def figshare():
 d=get('https://api.figshare.com/v2/articles/24448108').json();out={'doi':d['doi'],'title':d['title'],'inventory':[(f['name'],f['size']) for f in d['files']],'files':[]}
 for f in d['files']:
  if f['size']>10_000_000 or not re.search(r'geo|island|metadata|readme|code|region|archip',f['name'],re.I):continue
  try:
   b=get(f['downloadUrl']).content;assert len(b)==f['size']
   if f.get('computed_md5'):assert hashlib.md5(b).hexdigest()==f['computed_md5']
   out['files'].append(write(P/'Figshare'/f['name'],b))
  except Exception as e:out['files'].append(dict(path=f['name'],error=str(e)[:180]))
 return out
def supplement():
 u='https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41467-024-51556-7/MediaObjects/41467_2024_51556_MOESM3_ESM.xlsx'
 # Fetch the metadata listing first to avoid guessing file numbering; exact links.
 from bs4 import BeautifulSoup
 page=get('https://www.ebi.ac.uk/europepmc/webservices/rest/MED/39174445/fullTextXML') if False else get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11343744/fullTextXML')
 soup=BeautifulSoup(page.content,'xml');files=[]
 for tag in soup.find_all('supplementary-material'):
  title=' '.join(tag.stripped_strings)
  for m in tag.find_all('media'):
   name=m.get('xlink:href','')
   if 'Supplementary Data 3' not in title and 'Supplementary Data 1' not in title:continue
   if not name.lower().endswith(('.xlsx','.csv')):continue
   try:
    url='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11343744/supplementaryFiles'
    # Archive can contain multiple files; retrieve only desired original data table.
    import io,zipfile
    z=zipfile.ZipFile(io.BytesIO(get(url).content))
    n=next(k for k in z.namelist() if pathlib.Path(k).name==pathlib.Path(name).name)
    files.append(write(P/'Supplement'/pathlib.Path(name).name,z.read(n)))
   except Exception as e:files.append(dict(path=name,error=str(e)[:180]))
 return {'files':files,'doi':'10.1038/s41467-024-51556-7'}
def safe(f):
 try:return f()
 except Exception as e:return {'error':str(e)[:350]}
tasks={'SAR':lambda:repo('txm676/global_plant_ISAR','SAR'),'Asteraceae':lambda:repo('Lizzie-Roeble/Macroecology_Island_Asteraceae','Asteraceae'),'Figshare':figshare,'Supplement':supplement}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:r=dict(zip(tasks,pool.map(safe,tasks.values())))
(P/'receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r)[:30000],flush=True)
