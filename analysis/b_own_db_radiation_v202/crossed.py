"""Complete 2 plant species x 2 islands controls on common observed profiles.
All four cells observed; partitions plant-identity vs geographic turnover.
Not a speciation test: widespread congeners are geographic controls."""
import itertools,gzip,json
import numpy as np,pandas as pd
from integrate202 import O,P,load
from dual import keep,breakdown
from paired_excess import model
K=['island_id','genus','block'];I=['island_id','genus','sa','sb']
def main():
 n,l,reg=load();d,pool=keep(l,reg);p=pd.read_csv(O/'pairs.csv.gz',low_memory=False)
 rows=[]; seen=set()
 for r in p[~p.conspecific].itertuples(index=False):
  i,j=r.island_id.split('|');a,b=sorted([r.sa,r.sb]);k=(r.island_id,r.genus,a,b)
  if k in seen:continue
  seen.add(k)
  w=[d.get((i,a)),d.get((i,b)),d.get((j,a)),d.get((j,b))]
  if any(x is None for x in w):continue
  # Jointly observed 2x2 cells. Same observed visitor set, identical scoring
  # scale; difference-in-contrasts eliminates profile degree imbalance.
  def avg(ps):return np.mean([breakdown(w[x],w[y]) for x,y in ps],axis=0)
  different_within=avg([(0,1),(2,3)])
  same_across=avg([(0,2),(1,3)])
  different_across=avg([(0,3),(1,2)])
  z=dict(island_id=r.island_id,genus=r.genus,sa=a,sb=b,block=r.block,degree=min(map(len,w)),log_distance=r.log_distance,fd=r.fd,local_backup=r.local_backup,fragment=r.fragment,climate_heterogeneity=r.climate_heterogeneity,pool_log_visitors=r.pool_log_visitors)
  for t,x,y,u in zip(['guild','replacement','identity'],different_within,same_across,different_across):
   z[t+'_plant']=x;z[t+'_geo']=y;z[t+'_joint']=u
   z[t+'_plant_minus_geo']=x-y;z[t+'_plant_increment']=u-y
  # Sum probability categories closes identically in all comparisons.
  assert abs(sum(z[t+'_plant_minus_geo'] for t in ('guild','replacement','identity')))<1e-9
  assert abs(sum(z[t+'_plant_increment'] for t in ('guild','replacement','identity')))<1e-9
  rows.append(z)
 q=pd.DataFrame(rows);q.to_csv(O/'crossed_pair_rows.csv.gz',index=False)
 out={};mom={};support={}
 for m in (1,2,3):
  w=q[q.degree.ge(m)].copy()
  support[str(m)]={'pairs':len(w),'units':len(w[K].drop_duplicates()),'genera':w.genus.nunique(),'geographic_pairs':w.island_id.nunique(),'blocks':w.block.nunique()}
  for spec,tt in [('mean',[]),('context',['fd','local_backup','log_distance','pool_log_visitors']),('terrain',['fd','local_backup','log_distance','pool_log_visitors','fragment','climate_heterogeneity'])]:
   for y0 in ['plant_minus_geo','plant_increment']:
    ys=[t+'_'+y0 for t in ('guild','replacement','identity')]
    z=w.dropna(subset=ys+tt).groupby(K)[ys+tt].mean().reset_index()
    for y in ys:
     key=f'{m}/{spec}/{y}';r,b=model(z,y,tt,['mean','fd','local_backup'])
     out[key]=r
     if b is not None:mom[key]=b
  for y0 in ('plant','geo','joint'):
   cs=[t+'_'+y0 for t in ('guild','replacement','identity')]
   z=w.groupby(K)[cs].mean().reset_index()
   if len(z):
    weights=1/z.groupby('island_id').island_id.transform('size')
    support[str(m)][y0]={k:float(np.average(z[k],weights=weights)) for k in cs}
 data=dict(support=support,results=out,moments=mom)
 (O/'crossed_results.json.gz').write_bytes(gzip.compress(json.dumps(data,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
 print(json.dumps(support,indent=2),flush=True);print('fits',len(mom))
if __name__=='__main__':main()
