"""Joint response macro models on fixed, common comparison pairs; broad flora
carrier and directly observed guild carrier are separate estimands.
Strict endemic endpoint / disjoint native ranges proxy, not speciation rates."""
import pathlib,sys,json,gzip
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v214'))
from macro214 import P,fit_multi,support
from traits216 import trait_maps,attach,A
O=P/'v216_owner';O.mkdir(exist_ok=True)
def summ(q,ys):
 if not len(q):return {'pairs':0}
 u=q.groupby(['block','island_id','genus'])[ys].mean().reset_index()
 v=u.groupby(['block','island_id'])[ys].mean().reset_index();w=v.groupby('block')[ys].mean()
 return {'support':support(q),'balanced':{k:float(x) if np.isfinite(x) else None for k,x in w.mean().items()},'archipelago_means':{str(k):{c:float(x) if np.isfinite(x) else None for c,x in a.items()} for k,a in w.iterrows()}}
def main():
 m,mnum,tr=trait_maps()
 base=pd.read_csv(P/'v215_owner/direct215.csv.gz',low_memory=False);broad=pd.read_csv(P/'v214_owner/pairs214_m2.csv.gz',low_memory=False)
 # Keep one common response panel: geographic state only for distinct congeners.
 direct=attach(base,m,mnum);broad=attach(broad,m,mnum)
 if (O/'direct216_augmented.csv.gz').exists():
  aug=attach(pd.read_csv(O/'direct216_augmented.csv.gz',low_memory=False),m,mnum)
 else:aug=direct.iloc[:0].copy()
 models={};mm={};coverage={};details={};focus=['fd','fragment','climate_heterogeneity','log_distance','fd_between','strict_geo','disjoint_geo','guild','pool_guild_gap','outer_gap','area']
 carriers={'named':direct,'broad':broad}
 if len(aug):carriers['expanded']=aug
 if (O/'broad216_updated.csv.gz').exists():carriers['broad_updated']=attach(pd.read_csv(O/'broad216_updated.csv.gz',low_memory=False),m,mnum)
 if (O/'local216_pairs.csv.gz').exists():carriers['source_local']=attach(pd.read_csv(O/'local216_pairs.csv.gz',low_memory=False),m,mnum)
 for nm,q0 in carriers.items():
  q0=q0.copy();q0=q0[~q0.conspecific&q0.origin.isin(['oceanic','continental'])];q0['strict_geo']=q0.strict.astype(float);
  if 'strict_known' in q0:q0['strict_geo']=q0.strict_geo.where(q0.strict_known)
  q0['disjoint_geo']=q0.disjoint.astype(float);q0['oceanic']=q0.origin.eq('oceanic').astype(float);q0['fd_between']=q0.fd*q0.between
  for gate,q in [('m1',q0),('m2',q0[q0.degree.ge(2)] if 'degree' in q0 else q0)]:
   if nm.startswith('broad') and gate=='m2':continue
   for ori,x in [('all',q),('oceanic',q[q.origin.eq('oceanic')])]:
    for scale,z in [('within',x[x.between.eq(0)]),('between',x[x.between.eq(1)]),('pooled',x)]:
     tag=f'{nm}/{gate}/{ori}/{scale}'
     ys=['color_symmetry','morphology','floral_any']+['v17_'+x for x in A]+['measured_canary_max_flower_length','measured_flores_corolla_depth']
     if 'guild' in z:ys+=['guild','preservation','identity']
     d={'carrier':support(z),'complete':{y:support(z.dropna(subset=[y])) for y in ys if y in z}}
     if 'guild' in z:
      d['joint']={y:support(z.dropna(subset=[y,'guild'])) for y in ys if y not in ('guild','identity','preservation') and y in z}
      d['strict_joint']={y:support(z[z.strict].dropna(subset=[y,'guild'])) for y in ys if y not in ('guild','identity','preservation') and y in z}
     details[tag]=d
     base_terms=['fd','pool_log_visitors','area','outer_gap','nearest_island','fragment','climate_heterogeneity']+(['oceanic'] if ori=='all' else [])
     if 'guild' in z:base_terms+=['log_degree','log_degree_imbalance']
     if scale=='between':base_terms+=['log_distance']+(['pool_guild_gap'] if 'pool_guild_gap' in z else [])
     if scale=='pooled':base_terms+=['between','fd_between','log_distance']
     light=['fd','pool_log_visitors','area']+(['oceanic'] if ori=='all' else [])+(['log_degree'] if 'guild' in z else [])+(['log_distance'] if scale=='between' else ['between','fd_between','log_distance'] if scale=='pooled' else [])
     red=['fd','pool_log_visitors','fragment','climate_heterogeneity']+(['oceanic'] if ori=='all' else [])+(['log_degree'] if 'guild' in z else [])+(['log_distance'] if scale=='between' else ['between','fd_between','log_distance'] if scale=='pooled' else [])
     def fit(k,outs,tt):
      v=z.dropna(subset=outs+tt);coverage[k]=support(v)
      a,b=fit_multi(v,outs,tt,focus);models[k]=a
      if b:mm[k]=b
     # Primary same-species-set geography vs floral traits (direct guild only on observed carrier).
     for y in ['color_symmetry','morphology','floral_any','measured_canary_max_flower_length']+['v17_'+u for u in A]:
      if y not in z:continue
      for ge in ['strict_geo']+(['disjoint_geo'] if scale=='between' else []):
       for label,tt in [('full',base_terms),('reduced',red),('light',light)]:
        outs=[ge,y]+(['guild'] if 'guild' in z else [])
        fit(tag+'/'+ge+'/'+y+'/'+label,outs,tt)
       zz=z.dropna(subset=[ge,y]+(['guild'] if 'guild' in z else []))
       if y in ['color_symmetry','floral_any','measured_canary_max_flower_length']:
        details[tag][ge+'_'+y]=summ(zz,[ge,y]+(['guild'] if 'guild' in z else []))
      if 'guild' in z:
       for label,tt in [('full',base_terms),('reduced',red),('light',light)]:
        fit(tag+'/guild_flower/'+y+'/'+label,['guild',y],tt)
        # Flower divergence conditional on realized visitation and geography:
        fit(tag+'/guild_link/'+y+'/'+label,[y],tt+['guild'])
     if 'guild' in z:
      for label,tt in [('full',base_terms),('reduced',red),('light',light)]:
       fit(tag+'/geo_guild/'+label,['strict_geo','guild'],tt)
   # Separate matched-scale contrast: NOT a comparison of same-species pairs with flower distance forced zero.
  q0.to_csv(O/('carrier_'+nm+'.csv.gz'),index=False)
 v={'receipt':{'fits':len(mm),'attempts':len(models),'traits':tr,'direct_carrier':support(direct),'broad_carrier':support(broad),'expanded_carrier':support(aug) if len(aug) else None},'results':models,'moments':mm,'coverage':coverage,'descriptive':details}
 (O/'macro216.json.gz').write_bytes(gzip.compress(json.dumps(v,separators=(',',':'),allow_nan=False).encode(),mtime=0));print(v['receipt'])
if __name__=='__main__':main()
