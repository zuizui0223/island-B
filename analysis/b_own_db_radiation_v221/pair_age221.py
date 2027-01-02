"""Age-adjusted local congener pair associations, preserving individual pair ages.
Weights equal genus × island-pair; archipelago/genus clustered intervals."""
from pathlib import Path
import sys,gzip,json
import numpy as np,pandas as pd
from tree221 import Tree
P=Path('private_inputs');O=P/'v221_owner';H=Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v220'))
from model220 import fit,support
models={};mom={};summ={}
def add(tag,v,ys,tt,inter=[],within=False):
 w=v.dropna(subset=ys+tt);r,m=fit(w,ys,tt,inter,within=within,weight='pair')
 models[tag]=r
 summ[tag]={'comparisons':len(w),'unique_species_pairs':len({tuple(sorted(x)) for x in zip(w.sa,w.sb)}),'unique_island_pairs':w.island_id.nunique(),'median_age_Ma':float(w.tree_age.median()) if len(w) else None}
 if m:mom[tag]=m
for tp in ['GBOTB','GBMB']:
 t=Tree(P/'v221_trees'/f'{tp}.tre')
 for panel,f in [('broad','carrier_broad_updated.csv.gz'),('direct','carrier_expanded.csv.gz')]:
  d=pd.read_csv(P/'v216_owner'/f,low_memory=False);d=d[~d.conspecific&d.sa.isin(t.tips)&d.sb.isin(t.tips)].copy();d['tree_age'],d['tree_sister']=t.pairage(d.sa,d.sb);d=d[d.tree_age.gt(.001)]
  d['strictR']=d.strict.astype(float).where(d.strict_known);d['disjointR']=d.disjoint.astype(float);d['flowerR']=d.color_symmetry;d['climateR']=d.climate_res;d['logage']=np.log(d.tree_age);d['pair']=d.island_id+'|'+d.genus;d['oceanic']=d.origin.eq('oceanic').astype(float)
  if panel=='direct':d['guildR']=d.guild
  for ori,q in [('all',d),('oceanic',d[d.origin.eq('oceanic')])]:
   for scale,w in [('within',q[q.between.eq(0)]),('between',q[q.between.eq(1)])]:
    for gate,u in [('allpairs',w),('sisters',w[w.tree_sister])]:
     if gate=='sisters' and tp=='GBMB':continue
     tag=f'{tp}/{panel}/{ori}/{scale}/{gate}'
     if panel=='broad':out=[('joint',['strictR','flowerR','climateR'])]
     else:out=[('joint',['strictR','flowerR','climateR','guildR']),('visitor',['strictR','guildR'])]
     for label,yy in out:
      ys=yy+(['disjointR'] if scale=='between' else [])
      geo=['logage','area','fragment','climate_heterogeneity','outer_gap','nearest_island']+(['log_cells'] if label=='joint' else [])+(['log_distance'] if scale=='between' else [])+(['oceanic'] if ori=='all' else [])+(['log_degree','log_degree_imbalance'] if panel=='direct' else [])
      add(tag+'/'+label+'/geo',u,ys,geo)
      add(tag+'/'+label+'/age_geo',u,ys,geo,[('logage','fragment'),('logage','climate_heterogeneity')])
      tt=geo+['fd','pool_log_visitors']+(['pool_guild_gap'] if panel=='direct' and scale=='between' else [])
      add(tag+'/'+label+'/FD',u,ys,tt)
      add(tag+'/'+label+'/age_FD',u,ys,tt,[('logage','fd'),('logage','climate_heterogeneity')])
      if gate=='allpairs':
       add(tag+'/'+label+'/geo_within_arch',u,ys,[x for x in geo if x!='oceanic'],within=True)
       add(tag+'/'+label+'/FD_within_arch',u,ys,[x for x in tt if x!='oceanic'],within=True)
  print(tp,panel,'fits',len(mom),flush=True)
v={'models':models,'moments':mom,'summaries':summ}
(O/'pair_age_result.json.gz').write_bytes(gzip.compress(json.dumps(v,separators=(',',':'),allow_nan=False).encode(),mtime=0))
print('fits',len(mom),'attempted',len(models))
