"""Randomize joint flower profiles within the observed species union while fixing
the exact numbers present only on A, shared, or only on B. Shape and color are
moved together; this conditions on observed taxonomic turnover and alpha richness."""
from pathlib import Path
import sys,collections,json
import pandas as pd,numpy as np
H=Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v216'))
from traits216 import trait_maps
P=Path('private_inputs');O=P/'v220_owner'
def main():
 m,_,_=trait_maps();a=['flower_primary_color','floral_symmetry'];sg={s:tuple(m[k][s] for k in a) for s in set(m[a[0]])&set(m[a[1]])}
 keys=sorted({(j,k) for v in sg.values() for j,st in enumerate(v) for k in st.split('|')});ix={k:i for i,k in enumerate(keys)}
 prof={}
 for s,v in sg.items():
  p=np.zeros(len(keys))
  for j,st in enumerate(v):
   for k in st.split('|'):p[ix[j,k]]=1/len(st.split('|'))/2
  prof[s]=p
 n=pd.read_csv(P/'v216_owner/native216.csv.gz');n=n[n.species.isin(sg)]
 R=n.groupby(['island_id','genus']).species.agg(set).to_dict()
 l=pd.read_csv(P/'v216_owner/named216.csv.gz');l=l[l.guild.ne('unresolved')]
 b=l[['visitor_key','guild']].drop_duplicates();bad=set(b[b.visitor_key.duplicated(False)].visitor_key);l=l[~l.visitor_key.isin(bad)]
 deg=l.groupby(['island_id','species']).visitor_key.nunique().to_dict()
 rng=np.random.default_rng(220)
 for f in ['broad','direct']:
  d=pd.read_csv(O/(f+'220.csv.gz'),low_memory=False);null=[];obs=[]
  for r in d.itertuples(index=False):
   A=R[r.i,r.genus];B=R[r.j,r.genus]
   if f=='direct':
    A={s for s in A if deg.get((r.i,s),0)>=r.gate};B={s for s in B if deg.get((r.j,s),0)>=r.gate}
   assert len(A)==r.n_a and len(B)==r.n_b
   u=sorted(A|B);M=np.array([prof[s] for s in u]);w=np.array([(1/len(A) if s in A else 0)-(1/len(B) if s in B else 0) for s in u])
   observed=.5*np.abs(w@M).sum();assert abs(observed-r.flower)<1e-9
   if len(u)<=1 or np.allclose(w,0):e=observed
   else:
    perm=np.argsort(rng.random((128,len(u))),axis=1);e=float(.5*np.abs(w[perm]@M).sum(axis=1).mean())
   null.append(e);obs.append(observed)
  d['flower_tv_null']=null;d['flower_tv_excess']=np.array(obs)-np.array(null)
  d.to_csv(O/(f+'220_null.csv.gz'),index=False)
  print(f,len(d),'mean',d[['flower','flower_tv_null','flower_tv_excess']].mean().to_dict(),flush=True)
if __name__=='__main__':main()
