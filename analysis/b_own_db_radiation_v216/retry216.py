"""Official public GIFT API exact numeric list IDs; download native and endemic lists.
API parameter spelling is inspected from publicly available package source."""
import concurrent.futures as cf, pathlib,requests,json,hashlib
P=pathlib.Path('b_v216_retry');P.mkdir(exist_ok=True)
U='https://gift.uni-goettingen.de/api/extended/index.php'
def get(u,params=None):
 r=requests.get(u,params=params,timeout=(15,70),headers={'User-Agent':'IslandB research retrieval'});r.raise_for_status();return r
# Save official public R package source and original response for provenance.
try:
 r=get('https://raw.githubusercontent.com/biogeomacro/GIFT/master/R/GIFT_checklists_raw.R');(P/'GIFT_checklists_raw.R.txt').write_bytes(r.content)
except Exception as e:print('R source',e)
def one(id):
 errs=[]
 for args in [{},{'taxonid':2,'namesmatched':1,'filter':0},{'taxonid':2,'namesmatched':1,'filter':1},{'taxonid':2,'namesmatched':'TRUE','filter':'none'},{'taxonid':2,'namesmatched':'yes','filter':'all'}]:
  try:
   r=get(U,{'query':'checklists','listid':id,**args});q=r.json()
   if not isinstance(q,list) or not len(q):raise ValueError(str(q)[:200])
   name=f'list_{id}.json';(P/name).write_bytes(r.content)
   return id,dict(ok=True,args=args,rows=len(q),file=name,sha256=hashlib.sha256(r.content).hexdigest(),url=r.url)
  except Exception as e:errs.append(str(e)[:150])
 return id,dict(ok=False,errors=errs)
with cf.ThreadPoolExecutor(max_workers=5) as e:v=dict(e.map(one,[767,15735,15737,15739,16149]))
(P/'receipt.json').write_text(json.dumps(v,indent=2));print(json.dumps(v,indent=2))
