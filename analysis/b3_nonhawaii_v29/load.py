import pandas as pd,concurrent.futures,json,subprocess,hashlib
from pathlib import Path
g=pd.read_csv('v29/lists.csv').query('restricted==0 and native_indicated==1')
assert g.entity_ID.nunique()>=110
folder=Path('v29/cache');folder.mkdir(exist_ok=True)
def get(r):
 p=folder/(str(r.list_ID)+'.json')
 url=f'https://gift.uni-goettingen.de/api/extended/index3.2.php?query=checklists&listid={r.list_ID}&taxonid={r.taxon_ID}&namesmatched=0&filter=native'
 try:
    if not p.exists():p.write_bytes(subprocess.check_output(['curl','-fsSL','--max-time','70','--retry','1',url]))
    a=json.loads(p.read_bytes())
    assert a and all(int(x['entity_ID'])==r.entity_ID and int(x['list_ID'])==r.list_ID for x in a)
    b={x['work_species'] for x in a if str(x['native'])=='1' and not x.get('quest_native') and not x.get('questionable') and x['work_species']}
    assert b
    return [r.entity_ID,r.list_ID,len(b),hashlib.sha256(p.read_bytes()).hexdigest()]
 except Exception as err:
    print('failed',r.list_ID,err,flush=True)
    if p.exists():p.unlink()
with concurrent.futures.ThreadPoolExecutor(6) as pool:
 rows=[x for x in pool.map(get,g.itertuples()) if x]
pd.DataFrame(rows,columns=['entity','list','n','digest']).to_csv('v29/manifest.csv',index=False)
print(len(rows))
