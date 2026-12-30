"""Recompute binary-node endpoint partitions on the exact fixed v172 carriers."""
import argparse,pathlib,subprocess,json,concurrent.futures,importlib.util
import pandas as pd,numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]
s=importlib.util.spec_from_file_location('replay172',ROOT/'b_own_db_radiation_v172/replay.py');v=importlib.util.module_from_spec(s);s.loader.exec_module(v)
NEW=['binary_split','overlap_split','disjoint_split','same_ancestral','disjoint_retained','strict_single_same','same_singleton_daughters','polytomy_split','multi_time','binary_nodes','polytomy_nodes']
def compute(p,exe,kind):
    src=p/f'v172_{kind}';dest=p/'v174'/kind;dest.mkdir(parents=True,exist_ok=True)
    with open(src/'cases.txt') as fi,open(dest/'out.txt','w') as fo:subprocess.run([str(exe)],stdin=fi,stdout=fo,check=True)
    z=pd.read_csv(dest/'out.txt',sep=' ',names=v.COL+NEW)
    d=pd.read_csv(src/'recon.csv.gz').merge(z,on='case',validate='one_to_one',suffixes=('','_new'))
    assert len(d)==len(z)
    for name in v.COL[1:]:
        assert np.allclose(d[name],d.pop(name+'_new'),atol=1e-8,rtol=1e-8),name
    assert np.allclose(d.binary_split+d.polytomy_split,d.regional_split,atol=1e-7)
    assert np.allclose(d.overlap_split+d.disjoint_split,d.binary_split,atol=1e-7)
    assert (d.strict_single_same<=d.same_singleton_daughters+1e-8).all() and (d.same_singleton_daughters<=d.same_ancestral+1e-8).all()
    assert (d.same_ancestral<=d.overlap_split+1e-8).all() and (d.disjoint_retained<=d.disjoint_split+1e-8).all()
    d.to_csv(dest/'recon.csv.gz',index=False)
    receipt={}
    for key,q in d.groupby('protocol'):
        receipt[key]={'rows':len(q),'regions':int(q.island_id.nunique()),'genera':int(q.genus.nunique()),**{s:float(q[s].sum()) for s in ['regional_split','local_time','total_time']+NEW}}
    (dest/'receipt.json').write_text(json.dumps(receipt,indent=2));print(kind,len(d),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--exe',type=pathlib.Path,required=True);b=a.parse_args()
    with concurrent.futures.ThreadPoolExecutor(3) as ex:list(ex.map(lambda k:compute(b.private,b.exe,k),['ranges','matched','functional']))
