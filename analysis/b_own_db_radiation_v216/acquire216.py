"""Fetch publicly released native status checklists and original ecological datasets.
Do not bypass authenticated or restricted data. All source bytes and failures have receipts."""
import concurrent.futures as cf, hashlib, json, pathlib, re, requests, zipfile, io
P=pathlib.Path('b_v216_sources');P.mkdir(exist_ok=True)
def get(url,params=None):
 r=requests.get(url,params=params,headers={'User-Agent':'IslandB research retrieval (public datasets)'},timeout=(15,90));r.raise_for_status();return r
def write(d,name,b,url):
 if len(b)<1:raise ValueError('empty')
 if name.endswith('.pdf'):assert b.startswith(b'%PDF')
 if name.endswith(('.zip','.xlsx')):assert zipfile.is_zipfile(io.BytesIO(b))
 (d/name).write_bytes(b);return {'name':name,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'url':url}
def direct(d,url,name):
 r=get(url);return [write(d,name,r.content,r.url)]
API='https://gift.uni-goettingen.de/api/extended/index.php'
def gift(d):
 r=get(API,{'query':'lists'});meta=r.json();rec=[write(d,'lists.json',r.content,r.url)]
 # Exact public geographic labels; no private taxon list is transmitted.
 keys={'haha-jima','chichi-jima, bonin','ani-jima','ototo-jima','bonin islands','ogasawara islands'}
 rows=[x for x in meta if str(x.get('geo_entity','')).strip().lower() in keys]
 (d/'selected.json').write_text(json.dumps(rows,indent=2))
 for x in rows:
  if str(x.get('restricted','')).lower() in ['1','true','yes']:continue
  try:
   r=get(API,{'query':'checklists','listid':x['list_ID'],'namesmatched':'TRUE','filter':'FALSE'})
   r.json();rec.append(write(d,'list_'+str(x['list_ID'])+'.json',r.content,r.url))
  except Exception as e:rec.append({'list_ID':x.get('list_ID'),'error':str(e)[:220]})
 return rec
def zen(d,record):
 r=get(f'https://zenodo.org/api/records/{record}');meta=r.json();rec=[write(d,'metadata.json',r.content,r.url)]
 for f in meta.get('files',[]):
  name=pathlib.Path(f['key']).name
  if f['size']<=100_000_000 and name.lower().endswith(('.zip','.pdf','.xlsx','.xls','.csv','.tsv','.txt','.json','.docx','.md')):
   try:
    r=get(f['links']['self']);assert hashlib.md5(r.content).hexdigest()==f['checksum'].split(':')[-1]
    rec.append(write(d,name,r.content,r.url))
   except Exception as e:rec.append({'file':name,'error':str(e)[:200]})
 return rec
def zen_title(d,phrase):
 r=get('https://zenodo.org/api/records',{'q':'title:"'+phrase+'"','size':10});v=r.json();rec=[write(d,'search.json',r.content,r.url)]
 for a in v['hits']['hits']:
  if phrase.lower() in a['metadata']['title'].lower():
   sub=d/str(a['id']);sub.mkdir(exist_ok=True);rec.extend(zen(sub,a['id']))
 return rec
def dryad(d,doi):
 r=get('https://datadryad.org/api/v2/datasets/doi:'+doi);v=r.json();rec=[write(d,'metadata.json',r.content,r.url)]
 # Mirror is a distinct public archive only when explicitly documented in the metadata.
 ids=re.findall(r'(?:zenodo.org/(?:record|records)/|10.5281/zenodo\.)(\d+)',json.dumps(v))
 for id in sorted(set(ids)):
  try:
   sub=d/id;sub.mkdir(exist_ok=True);rec.extend(zen(sub,id))
  except Exception as e:rec.append({'mirror':id,'error':str(e)[:200]})
 try:
  q=get('https://datadryad.org'+v['_links']['stash:version']['href']+'/files');f=q.json();rec.append(write(d,'files.json',q.content,q.url))
  for x in f.get('_embedded',{}).get('stash:files',[]):
   try:
    u='https://datadryad.org'+x['_links']['stash:download']['href'];r=get(u);name=pathlib.Path(x['path']).name;rec.append(write(d,name,r.content,r.url))
   except Exception as e:rec.append({'file':x.get('path'),'error':str(e)[:220]})
 except Exception as e:rec.append({'error':str(e)[:220]})
 return rec
S={'bonin_checklist':lambda d:direct(d,'https://ogasawara-info.jp/pdf/isan/shulist.pdf','checklist.pdf'),'gift_bonin':gift,
   'hawaii_lobelioids':lambda d:dryad(d,'10.5061/dryad.sj3tx96kr'),
   'hawaii_lobelioids_zen':lambda d:zen_title(d,'Bird extinctions shift bill-flower trait matching in Hawaiian lobelioids'),
   'hawaii_2018':lambda d:dryad(d,'10.5061/dryad.436c0'),
   'galapagos_2015':lambda d:zen(d,18177380)}
def run(x):
 name,f=x;d=P/name;d.mkdir(exist_ok=True)
 try:return name,{'ok':True,'files':f(d)}
 except Exception as e:return name,{'ok':False,'error':str(e)[:350]}
with cf.ThreadPoolExecutor(max_workers=6) as e:rec=dict(e.map(run,S.items()))
(P/'receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=1))
