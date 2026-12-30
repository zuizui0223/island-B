"""Replay v171 exact dated trees and observed multi-island masks; private records stay local."""
import argparse,pathlib,subprocess,json
import pandas as pd,numpy as np
COL=['case','entry','exit','local_gains','external_gains','branch','regional_split','same_island_split','local_tips','expected_occ','observed_occ','observed_multi','gains','losses','local_time','total_time','occ_branch','loglik']
OLD=['entry','exit','move','branch','regional_split','same_split','local_tips','changes','score']
PROTOCOLS={'primary250':[('range250',0,.05,.05),('range_slow250',0,.02,.02),('range_fast250',0,.15,.15),('range_unknown250',1,.05,.05)],'distance500':[('range500',0,.05,.05)],'full250':[('range_full250',0,.05,.05)]}
def run(exe,dest,meta):
    with open(dest/'cases.txt') as fi,open(dest/'out.txt','w') as fo:subprocess.run([str(exe)],stdin=fi,stdout=fo,check=True)
    z=pd.read_csv(dest/'out.txt',sep=' ',names=COL)
    d=meta.merge(z,on='case',validate='one_to_one');assert len(d)==len(meta)
    assert np.allclose(d.n_species,d.local_tips)
    assert (d.observed_occ>=d.n_species).all()
    d.to_csv(dest/'recon.csv.gz',index=False)
    receipt={}
    for prot,q in d.groupby('protocol'):
        receipt[prot]=dict(rows=len(q),regions=int(q.island_id.nunique()),genera=int(q.genus.nunique()),**{v:float(q[v].sum()) for v in ['n_species','endemic_n_matched']+COL[1:]})
    (dest/'receipt.json').write_text(json.dumps(receipt,indent=2))
    print('done',json.dumps(receipt),flush=True)
    return d
def main(p,exe):
    src=p/'v171_regional';dest=p/'v172_ranges';dest.mkdir(exist_ok=True)
    d=pd.read_csv(src/'recon.csv.gz').drop(columns=OLD).set_index('case')
    rows=[];i=0
    with open(src/'cases.txt') as fi,open(dest/'cases.txt','w') as fo:
        while (line:=fi.readline()):
            ix,n,k,mode,rate=line.split();ix=int(ix);n=int(n)
            lines=[fi.readline() for _ in range(n)]
            prot=d.loc[ix,'protocol']
            if prot not in PROTOCOLS:continue
            z=d.loc[ix].to_dict()
            for new,unc,g,l in PROTOCOLS[prot]:
                fo.write(f'{i} {n} {k} {unc} {g} {l}\n');fo.writelines(lines)
                rows.append(dict(z,protocol=new,case=i,old_case=ix));i+=1
    meta=pd.DataFrame(rows);print('cases',len(meta),flush=True)
    run(exe,dest,meta)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',type=pathlib.Path,required=True);p.add_argument('--exe',type=pathlib.Path,required=True);a=p.parse_args();main(a.private,a.exe)
