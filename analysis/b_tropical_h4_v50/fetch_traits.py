"""Fetch public GIFT species-level traits only, no private data sent."""
from pathlib import Path
import argparse, requests, json, hashlib
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
API='https://gift.uni-goettingen.de/api/extended/index2.0.php'
TRAITS={'3.3.1':8632,'1.2.1':216586,'1.1.1':235155}
def main(cache):
    cache.mkdir(parents=True,exist_ok=True)
    def get(job):
        trait,offset=job;p=cache/f'trait_{trait}_{offset}.json'
        if not p.exists():
            r=requests.get(API,params={'query':'traits','traitid':trait,'biasref':0,'biasderiv':0,'startat':offset},timeout=60);r.raise_for_status()
            x=r.json();assert isinstance(x,list),str(x)[:200];p.write_bytes(r.content)
        x=json.loads(p.read_text());assert isinstance(x,list)
        print(trait,offset,len(x),flush=True)
        return trait,offset,x
    jobs=[(t,o) for t,n in TRAITS.items() for o in range(0,n+10000,10000)]
    with ThreadPoolExecutor(max_workers=6) as ex:res=list(ex.map(get,jobs))
    meta=[]
    for t in TRAITS:
        chunks=sorted((o,x) for tt,o,x in res if tt==t)
        # Require contiguous pagination until first short page; empty tail only.
        seen_short=False;all_rows=[]
        for o,x in chunks:
            if seen_short:assert not x
            all_rows.extend(x);seen_short|=len(x)<10000
        assert seen_short and len(all_rows)>0
        d=pd.DataFrame(all_rows);assert {'work_ID','trait_value','agreement'}<=set(d)
        assert not d.work_ID.duplicated().any()
        d.to_csv(cache/f'{t}.csv',index=False)
        meta.append(dict(trait=t,rows=len(d),sha256=hashlib.sha256((cache/f'{t}.csv').read_bytes()).hexdigest()))
    pd.DataFrame(meta).to_csv(cache/'TRAIT_SOURCE.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cache',type=Path);main(p.parse_args().cache)
