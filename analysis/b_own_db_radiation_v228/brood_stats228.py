"""Reproduce the public network statistics without any owner records."""
import itertools,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import random_table
def hell(x,y):return float(1-np.sqrt(x*y).sum())
def mi(x):
 x=np.asarray(x,float);p=x/x.sum(axis=(-2,-1),keepdims=True);q=p.sum(axis=-1,keepdims=True)*p.sum(axis=-2,keepdims=True)
 with np.errstate(divide='ignore',invalid='ignore'):
  y=np.where(p>0,p*np.log(p/q),0)
 return y.sum(axis=(-2,-1))
def stats(mats):
 rng=np.random.default_rng(20270102);res={};B=9999
 for reg,w in itertools.groupby(sorted(mats,key=lambda v:v['region']),key=lambda v:v['region']):
  w=list(w);obs=[];null=[];pair=[]
  for m in w:
   x=np.array(m['counts']);obs.append(float(mi(x)));null.append(mi(random_table.rvs(x.sum(axis=1),x.sum(axis=0),size=B,random_state=rng)))
  allm=sorted(set.union(*[set(m['moths']) for m in w]))
  profiles={}
  for m in w:
   for s,row in zip(m['plants'],m['counts']):
    d=dict(zip(m['moths'],row));x=np.array([d.get(k,0) for k in allm],float);profiles[m['island'],s]=x/x.sum()
  for (a,x),(b,y) in itertools.combinations(profiles.items(),2):
   pair.append(dict(i=a[0],j=b[0],sa=a[1],sb=b[1],scale='within' if a[0]==b[0] else 'between_same' if a[1]==b[1] else 'between_distinct',identity=hell(x,y),guild=0.))
  d=pd.DataFrame(pair);ob=float(np.mean(obs));nu=np.mean(null,axis=0)
  res[reg]=dict(islands=len(w),profiles=len(profiles),plants=len(set(k[1] for k in profiles)),moth_taxa=len(allm),positive_links=sum(np.count_nonzero(m['counts']) for m in w),individual_records=sum(np.sum(m['counts']) for m in w).item(),mean_MI=ob,null_MI=float(nu.mean()),p=float((1+sum(nu>=ob-1e-12))/(B+1)),pairs=d.groupby('scale').identity.agg(['size','mean']).to_dict('index'))
 return res

if __name__=='__main__':
 R=Path(__file__).resolve().parent/'results'
 mats=json.loads((R/'brood_public.json').read_text());target=json.loads((R/'brood_summary.json').read_text())['results'];actual=stats(mats)
 def verify(a,b):
  if isinstance(a,dict):
   assert a.keys()==b.keys()
   for k in a:verify(a[k],b[k])
  else:assert np.isclose(a,b,rtol=1e-9,atol=1e-10),(a,b)
 verify(actual,target);print('Verified all seven original brood-pollination networks and conditional nulls.')
