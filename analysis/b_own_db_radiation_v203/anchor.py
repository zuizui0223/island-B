"""Directional matched anchor: replace one island's same host with a congener.
Measured trait belongs to retained reference species, not the unmeasured other.
Compare turnover attributable to host identity beyond same-host geography.
"""
import json,gzip,pathlib
import pandas as pd,numpy as np
from assurance import O,P,K,readtraits,prep_interactions,sup,model
Y=['guild_change','within_replacement','identity_equal'];A=[s+'_increment' for s in Y]
def main():
 q=pd.read_csv(O/'assurance_pair_context.csv.gz',low_memory=False)
 traits=readtraits();out={};mom={};receipt={};rows=[]
 for m in (1,2,3):
  z=q[q.degree.ge(m)].copy();co=z[z.conspecific];diff=z[~z.conspecific].copy()
  lu={(r.island_id,r.genus,r.sa):r for r in co.itertuples(index=False)}
  raw=[]
  for r in diff.itertuples(index=False):
   for s in (r.sa,r.sb):
    ref=lu.get((r.island_id,r.genus,s))
    if ref is None:continue
    d={k:getattr(r,k) for k in K+['strict','fd','local_backup','log_distance','pool_log_visitors','fragment','climate_heterogeneity','outer_gap','nearest_island']}
    d['anchor_species']=s;d['other_species']=r.sb if s==r.sa else r.sa
    d['log_degree_difference']=r.log_degree-ref.log_degree
    for y in Y:d[y+'_increment']=getattr(r,y)-getattr(ref,y)
    raw.append(d)
  w=pd.DataFrame(raw);w['m']=m
  assert np.max(np.abs(w[A].sum(axis=1)))<1e-9
  receipt[f'm{m}/all']=sup(w)
  for k,s in traits.items():
   a=w.assign(assurance=w.anchor_species.map(s)).dropna(subset=['assurance'])
   receipt[f'm{m}/{k}']=sup(a)
   if not len(a):continue
   for spec,tt,inter in [
    ('main',['assurance','fd','local_backup','log_distance','pool_log_visitors','log_degree_difference'],[]),
    ('fd',['assurance','fd','local_backup','log_distance','pool_log_visitors','log_degree_difference'],[('assurance','fd','assurance_fd')]),
    ('distance',['assurance','fd','local_backup','log_distance','pool_log_visitors','log_degree_difference'],[('assurance','log_distance','assurance_distance')]),
    ('terrain',['assurance','fd','local_backup','log_distance','pool_log_visitors','log_degree_difference','fragment','climate_heterogeneity','outer_gap','nearest_island'],[('assurance','fd','assurance_fd'),('assurance','log_distance','assurance_distance')])]:
    zz=a.dropna(subset=A+tt).groupby(K)[A+tt].mean().reset_index();zz=prep_interactions(zz,inter);t=tt+[x[2] for x in inter]
    for y in A:
     tag=f'm{m}/{k}/{spec}/{y}';r,b=model(zz,y,t,['mean']+t);out[tag]=r
     if b is not None:mom[tag]=b
    ks=[f'm{m}/{k}/{spec}/{y}' for y in A]
    if all(out[x]['status']=='fit' for x in ks):
     for t0 in out[ks[0]]['coefficients']:assert abs(sum(out[x]['coefficients'][t0]['beta'] for x in ks))<1e-8
  rows.append(w)
 pd.concat(rows).to_csv(O/'directional_anchor_pairs.csv.gz',index=False)
 d=dict(support=receipt,results=out,moments=mom)
 (O/'anchor_results.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
 print('fits',len(mom),'attempts',len(out),flush=True)
 for k,r in out.items():
  if k.startswith(('m1/candidate_auto','m2/candidate_auto','m3/candidate_auto','m2/raz_af_fruit')) and r['status']=='fit' and k.endswith('guild_change_increment'):
   print(k,r['support'],{t:r['coefficients'][t] for t in ['assurance','assurance_fd','assurance_distance'] if t in r['coefficients']},flush=True)
if __name__=='__main__':main()
