"""Download public GIFT name crosswalk; enforce unique IDs before joining."""
import argparse, json, hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd, requests
API='https://gift.uni-goettingen.de/api/extended/index2.0.php'
def main(p):
    step=10000
    def get(o):
        f=p/f'species_{o}.json'
        if not f.exists():
            r=requests.get(API,params={'query':'species','startat':o,'limit':step},timeout=60);r.raise_for_status();x=r.json();assert isinstance(x,list);f.write_bytes(r.content)
        x=json.loads(f.read_text());assert isinstance(x,list);print(o,len(x),flush=True);return x
    allrows=[]
    for start in range(0,1000000,step*8):
        with ThreadPoolExecutor(max_workers=5) as ex:pages=list(ex.map(get,range(start,start+step*8,step)))
        done=False
        for a in pages:
            if done:assert not a
            allrows.extend(a);done|=len(a)<step
        if done:break
    else:raise RuntimeError('No final page')
    d=pd.DataFrame(allrows);assert not d.work_ID.duplicated().any()
    d[['work_ID','work_species']].to_csv(p/'SPECIES.csv',index=False)
    print('species',len(d))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cache',type=Path);main(p.parse_args().cache)
