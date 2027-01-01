"""Acquire original public geological-classification sources; retain only
source files needed for island origin and geographic matching, not reanalysis
of the source biodiversity responses. Denied downloads not bypassed."""
import requests,json,pathlib,hashlib,zipfile,io,re,concurrent.futures
P=pathlib.Path('b_v206_sources');P.mkdir(exist_ok=True)
def get(u,timeout=70):
 r=requests.get(u,timeout=(15,timeout),headers={'User-Agent':'IslandB scholarly reproducibility'});r.raise_for_status();return r
def zen():
 d=get('https://zenodo.org/api/records/6325640').json()
 result={'doi':d['doi'],'title':d['metadata']['title'],'files':[]}
 (P/'zenodo_metadata.json').write_text(json.dumps(d))
 for f in d['files']:
  if f['key'] not in ['input.zip','05_data_preparation_combine_predictors.R','01_data_preparation_obtain_floras_from_GIFT.R'] and not re.search(r'output|data.*zip',f['key'],re.I):continue
  try:
   b=get(f['links']['self']).content;assert len(b)==f['size'];assert hashlib.md5(b).hexdigest()==f['checksum'].split(':')[-1]
   item=dict(name=f['key'],bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
   if zipfile.is_zipfile(io.BytesIO(b)):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
     item['inventory']=[(k.filename,k.file_size) for k in z.infolist()]
     # Preserve relevant tabular/geospatial files based on source filenames
     # and all small tables; large archives are not silently repackaged as source.
     dest=P/('zenodo_'+pathlib.Path(f['key']).stem);dest.mkdir(exist_ok=True)
     for m in z.infolist():
      if m.is_dir() or m.file_size>30_000_000:continue
      name=pathlib.Path(m.filename).name
      if re.search(r'island|geolog|gift|predictor|geograph|region|floras|spatial|shape|location|coord',name,re.I) or (m.file_size<1_500_000 and name.lower().endswith(('.csv','.txt','.xlsx','.rds','.rdata','.rda'))):
       (dest/name).write_bytes(z.read(m))
   else:(P/f['key']).write_bytes(b)
   result['files'].append(item)
  except Exception as ex: result['files'].append({'name':f['key'],'error':str(ex)[:300]})
 return result
def dry():
 d=get('https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.h44j0zpp5').json()
 vers=d['_links']['stash:version']['href'];files=get('https://datadryad.org'+vers+'/files').json()
 (P/'dryad_metadata.json').write_text(json.dumps(files))
 r=[]
 for f in files['_embedded']['stash:files']:
  try:
   b=get('https://datadryad.org'+f['_links']['stash:download']['href']).content
   if f.get('size'):assert len(b)==f['size']
   assert not b.startswith(b'<!DOCTYPE') and not b.startswith(b'<html')
   name=pathlib.Path(f['path']).name;(P/name).write_bytes(b);r.append(dict(name=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
  except Exception as ex:r.append(dict(name=f.get('path'),error=str(ex)[:200]))
 return r
def safe(f):
 try:return f()
 except Exception as ex:return {'error':str(ex)[:350]}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 results=dict(zip(['woodiness_geology','Bach_geology'],pool.map(safe,[zen,dry])))
(P/'receipt.json').write_text(json.dumps(results,indent=2));print(json.dumps(results)[:14000],flush=True)
