"""Retrieve public original archives and keep a precise source receipt."""
import requests,pathlib,hashlib,json,concurrent.futures,zipfile,io
P=pathlib.Path('b_v215_sources');P.mkdir(exist_ok=True)
def get(url):
 r=requests.get(url,timeout=(15,75),headers={'User-Agent':'IslandB ecological research public data retrieval'});r.raise_for_status();return r
def save(d,name,r,sha=None):
 b=r.content
 if sha:assert hashlib.md5(b).hexdigest()==sha
 if name.endswith(('.zip','.xlsx','.docx')):assert zipfile.is_zipfile(io.BytesIO(b))
 (d/name).write_bytes(b)
 return {'file':name,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'url':r.url}
def zen(d,id):
 r=get(f'https://zenodo.org/api/records/{id}');out=[save(d,'metadata.json',r)]
 for f in r.json().get('files',[]):
  if 0<f['size']<=200_000_000 and f['key'].lower().endswith(('.csv','.tsv','.xlsx','.xls','.zip','.txt','.docx','.json','.pdf')):
   out.append(save(d,pathlib.Path(f['key']).name,get(f['links']['self']),f['checksum'].split(':')[-1]))
 assert len(out)>1;return out
def gbif(d,id):
 r=get('https://api.gbif.org/v1/dataset/'+id);out=[save(d,'metadata.json',r)]
 ep=get('https://api.gbif.org/v1/dataset/'+id+'/endpoint');out.append(save(d,'endpoints.json',ep))
 for row in ep.json():
  if row.get('type')=='DWC_ARCHIVE':
   out.append(save(d,'dwca.zip',get(row['url'])));break
 # A single dataset API export, not inferred co-occurrences. Preserve raw fields.
 rows=[];offset=0
 while offset<50000:
  q=get(f'https://api.gbif.org/v1/occurrence/search?datasetKey={id}&limit=300&offset={offset}').json()
  rows.extend(q['results']);offset+=len(q['results'])
  if q['endOfRecords'] or not q['results']:break
 (d/'occurrence.json').write_text(json.dumps(rows));out.append({'file':'occurrence.json','rows':len(rows),'sha256':hashlib.sha256((d/'occurrence.json').read_bytes()).hexdigest()})
 return out
def direct(d,url,name):
 return [save(d,name,get(url))]
S={'dopi20':lambda d:zen(d,22876365),'teide':lambda d:zen(d,5008210),'azores_pollinators':lambda d:gbif(d,'db765f95-20f4-49ef-8fe4-b57228200a2e'),'bonaire_bees':lambda d:zen(d,14774722),'life4pollinators':lambda d:zen(d,15045829),'terceira_2025':lambda d:direct(d,'https://ipt.gbif.pt/ipt/archive.do?r=pollinators_terceira','dwca.zip')}
def one(q):
 k,f=q;d=P/k;d.mkdir(exist_ok=True)
 try:return k,{'ok':True,'files':f(d)}
 except Exception as e:return k,{'ok':False,'error':str(e)[:400]}
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as e:rec=dict(e.map(one,S.items()))
(P/'receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
