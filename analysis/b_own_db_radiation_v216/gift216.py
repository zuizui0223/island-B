"""Retrieve all public, exact-entity island checklists selected using public
GIFT metadata only. Do not infer native or endemic status from absences."""
import concurrent.futures as cf,pathlib,requests,json,hashlib,time
P=pathlib.Path('b_v216_gift');P.mkdir(exist_ok=True)
S=json.loads((pathlib.Path(__file__).parent/'gift_public_list_ids.json').read_text())
U='https://gift.uni-goettingen.de/api/extended/index.php'
def one(x):
 for j in range(2):
  try:
   r=requests.get(U,params={'query':'checklists','listid':x['list_ID']},timeout=(12,55));r.raise_for_status();d=r.json()
   assert isinstance(d,list) and len(d) and all(int(y['list_ID'])==x['list_ID'] for y in d)
   name=f"list_{x['list_ID']}.json";(P/name).write_bytes(r.content)
   return {**x,'ok':True,'rows':len(d),'sha256':hashlib.sha256(r.content).hexdigest(),'file':name}
  except Exception as e:
   error=str(e)[:180];time.sleep(1)
 return {**x,'ok':False,'error':error}
with cf.ThreadPoolExecutor(max_workers=8) as e:
 r=list(e.map(one,S))
(P/'receipt.json').write_text(json.dumps(r,indent=2));print('lists',len(r),'success',sum(x['ok'] for x in r),'rows',sum(x.get('rows',0) for x in r))
