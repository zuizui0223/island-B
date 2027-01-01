"""All climate-supported congeneric species pairs, independent of whether the
focal plants themselves were visited. Repeat the direct observed analysis with
the prior >=60% climate raster coverage requirement, and study completeness.
"""
import json,gzip,pathlib,numpy as np,pandas as pd
from species_pairs208 import O,P,K,fit_multi,support
from scipy.stats import t
def main():
 q=pd.read_csv(O/'pair_carrier.csv.gz',low_memory=False)
 r=pd.read_csv(P/'island_raster_metrics_v1461.csv.gz').set_index('island_id')
 ii=q.island_id.str.split('|',expand=True)
 q.loc[~(ii[0].map(r.climate_polygon_fraction).ge(.6)&ii[1].map(r.climate_polygon_fraction).ge(.6)),'climate_res']=np.nan
 rr={};mm={};sup={};ds={}
 def add(tag,w,ys,terms,within=False):
  z=w.dropna(subset=ys+terms).copy();sup[tag]=support(z)
  res,m=fit_multi(z,ys,terms,['fd','local_backup','af','fragment','climate_heterogeneity','fd_fragment','fd_af','fd_backup'],within);rr[tag]=res
  if m is not None:mm[tag]=m
 def inter(w,a,b,c):
  w=w.copy();g=w.groupby(K)[[a,b]].mean().reset_index().dropna();wt=1/g.groupby('island_id').island_id.transform('size')
  def z(x):
   if not len(g):return np.nan
   m=np.average(g[x],weights=wt);s=np.sqrt(np.average((g[x]-m)**2,weights=wt));return (w[x]-m)/s if s>1e-10 else np.nan
  w[c]=z(a)*z(b);return w
 axes=['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class']
 base=['fd','log_distance','pool_log_visitors','log_cells'];geo=base+['fragment','climate_heterogeneity','outer_gap','nearest_island']
 for origin,w0 in [('all',q),('oceanic',q[q.origin.eq('oceanic')]),('continental',q[q.origin.eq('continental')]),('oceanic_agree',q[q.origin.eq('oceanic')&q.agreement])]:
  for scope,w in [('congeners',w0[~w0.conspecific]),('disjoint',w0[w0.disjoint]),('strict',w0[w0.strict]),('molecular',w0[w0.phylo_strict.eq(1)&~w0.conspecific])]:
   tag=f'{origin}/{scope}'
   ds[tag]=support(w)
   add(tag+'/climate_all',w,['climate','climate_res'],base)
   for axis in axes:
    y=['climate','climate_res',axis]
    z=w.dropna(subset=y+base)
    for spec,tt in [('base',base),('geo',geo),('within_genus',base),('assurance',base+['local_backup','af'])]:
     add(tag+'/'+axis+'/'+spec,z,y,tt,spec=='within_genus')
    for mod,var in [('fd_fragment','fragment'),('fd_af','af'),('fd_backup','local_backup')]:
     z1=z.dropna(subset=[var]);z1=inter(z1,'fd',var,mod)
     add(tag+'/'+axis+'/'+mod,z1,y,base+[var,mod])
   for m in [1,2,3]:
    z=w[w.degree.ge(m)]
    y=['guild','identity','climate','climate_res']
    add(tag+f'/m{m}/joint',z,y,base+['log_degree'])
    for axis in axes:
     add(tag+f'/m{m}/'+axis,z,y+[axis],base+['log_degree'])
 # Strict same-species direct reference, both niches on identical endpoint slots.
 for origin,w in [('all',q),('oceanic',q[q.origin.eq('oceanic')]),('continental',q[q.origin.eq('continental')])]:
  for m in [1,2]:
   ys=['guild','identity','climate','climate_res'];tt=base+['log_degree'];z=w[w.degree.ge(m)].dropna(subset=ys+tt)
   by=z.groupby(K+['conspecific'])[ys+tt].mean().reset_index()
   v=by[~by.conspecific].merge(by[by.conspecific],on=K,suffixes=('','_same'),validate='one_to_one')
   v['strict']=False;v['disjoint']=False
   for a in ys:v[a]-=v[a+'_same']
   add(f'{origin}/anchor/m{m}',v,ys,tt)
 d=dict(results=rr,moments=mm,support=sup,base_support=ds,coverage_rule='polygon climate coverage >=0.60 for both islands; same rows on every outcome')
 (O/'complete_results.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('complete',len(mm),len(rr),flush=True)
 for k,x in rr.items():
  if x['status']=='fit' and (k.endswith('/base') or k.endswith('/joint') or k.endswith('/climate_all')) and ('oceanic/congeners' in k or 'oceanic/strict' in k or 'all/congeners/m2' in k):
   print(k,x['support'],x['coefficients'].get('fd'),flush=True)
if __name__=='__main__':main()
