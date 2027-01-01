"""Only anonymized sufficient statistics and public source receipts for CI.
Never publish own-DB plant/island pair rows, coordinates or private key.
"""
import argparse,gzip,json,pathlib,sys,hashlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
import runpy
old_moments=runpy.run_path(str(ROOT/'b_own_db_radiation_v192/compact.py'))['moments']
def read(p):return json.loads(p.read_text())
def model_payload(p,name):
    return {'result':read(p/f'{name}.json'),'model_moments':json.loads(gzip.decompress((p/f'{name}_moments.gz').read_bytes()))}
def main(p,previous,o):
    j=read(p/'inat_all/join_receipt.json');src=read(p/'inat_all/source_receipts.json')
    old=old_moments(previous/'with_canary');new=old_moments(p/'updated')
    a=pd.read_csv(p/'recent_replay/new_visit_links.csv.gz',keep_default_na=False)
    b=pd.read_csv(previous/'inat_recent/new_visit_links.csv.gz',keep_default_na=False)
    assert list(a)==list(b) and set(map(tuple,a.to_numpy()))==set(map(tuple,b.to_numpy()))
    rare=read(p/'rarefied/rarefied.json')
    for k,z in rare.items():
        s=z['summary'];n=s['units'];v=np.array(s['sum']);D=np.array(s['cross'])-np.outer(v,v)/n
        den=np.sqrt(np.outer(np.diag(D),np.diag(D)));R=np.divide(D,den,out=np.full_like(D,np.nan),where=den>0)
        z['mean']=(v/n).tolist();z['correlation']=[[float(a) if np.isfinite(a) else None for a in b] for b in R]
    out=dict(previous=old,updated=new,source=src,join=j,combined=read(p/'combined_receipt.json'),recent_exact_replay={'rows':len(a),'same_rows':True,'receipt':read(p/'recent_replay/join_receipt.json')},reference=model_payload(p/'reference','reference'),decomposition=model_payload(p/'decomposition','decomposition'),rarefied=rare)
    o.mkdir(parents=True,exist_ok=True)
    raw=gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':')).encode(),mtime=0)
    for i in range(0,len(raw),45000):(o/f'replay.gz.part{i//45000:02d}').write_bytes(raw[i:i+45000])
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private-results',type=pathlib.Path,required=True);a.add_argument('--previous',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private_results,v.previous,v.out)
