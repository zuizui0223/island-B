"""Broader <=20 Myr sensitivity for measured foraging range associations."""
from pathlib import Path
import sys,gzip,json
import numpy as np,pandas as pd
H=Path(__file__).resolve().parent;O=Path('private_inputs/v230_owner')
sys.path.insert(0,str(H.parent/'b_own_db_radiation_v220'));from model220 import fit
def main():
 r=json.load(gzip.open(O/'result230.json.gz'));d=pd.read_csv(O/'movement230.csv.gz',low_memory=False)
 for (mode,fam),v in d.groupby(['mode','family']):
  for ori,w in [('all',v),('oceanic',v[v.consensus])]:
   for sc,z in [('within',w[~w.between]),('between',w[w.between])]:
    q=z[z.age.le(20)&~z.conspecific&z.strict_known].copy();q['geo_status']=np.where(q.between,q.separate,q.strict).astype(float)
    for gate,v in [('degree1',q),('degree2',q[q.min_degree.ge(2)])]:
     v=v[v.move_cov.ge(.5)].copy()
     for ax in ['mean_move','move_context']:
      for inter in [[],[(ax,'frag250')]]:
       xs=[ax,'logage','degree','frag250','het']+(['dist'] if sc=='between' else [])
       for y in [['geo_status','guild_tv','within'],['guild_tv','within'],['within_excess','within_null','within_rawlog']]:
        key=['block','origin','pair','i','j','genus'];cols=y+xs
        a=v.dropna(subset=cols).groupby(key+['sa','sb'],as_index=False)[cols].mean().groupby(key,as_index=False)[cols].mean()
        k='/'.join(['move_near20',mode,fam,ori,sc,gate,ax,y[0],str(bool(inter))]);m,mm=fit(a,y,xs,inter,'pair')
        r['models'][k]=m
        if mm:r['moments'][k]=mm
 r['receipt'].update({'fit_models':len(r['moments']),'attempts':len(r['models'])})
 (O/'result230.json.gz').write_bytes(gzip.compress(json.dumps(r,allow_nan=False,separators=(',',':')).encode(),mtime=0));print(r['receipt']['fit_models'],r['receipt']['attempts'])
if __name__=='__main__':main()
