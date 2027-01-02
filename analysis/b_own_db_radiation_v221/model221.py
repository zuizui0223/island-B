from pathlib import Path
import sys,json,gzip
import numpy as np,pandas as pd
H=Path(__file__).resolve().parent;O=Path('private_inputs/v221_owner')
sys.path.insert(0,str(H.parent/'b_own_db_radiation_v220'))
from model220 import fit,support,summary
def main():
 d=pd.read_csv(O/'rates221.csv.gz',low_memory=False);p=pd.read_csv(O/'pairs221.csv.gz',low_memory=False)
 rec=json.loads((O/'receipt221.json').read_text());models={};mom={};summ={}
 # Measure tree/status coverage relative to the complete documented native roster, not just the selected tree denominator.
 native=pd.read_csv('private_inputs/v216_owner/native216.csv.gz')
 g=pd.read_csv('private_inputs/restore_v207/origin_crosswalk.csv').drop_duplicates('island_id')
 g=g[g.origin.notna()&g.archipelago.notna()&g.strict_area.eq(1)].copy()
 g['reg']=g.archipelago+'|'+np.where(g.origin.eq('oceanic'),'oceanic','continental')
 native=native.merge(g[['island_id','reg']],on='island_id',validate='many_to_one')
 rosters={}
 for scale,key in [('island','island_id'),('arch','reg')]:
  rosters[scale]=native.groupby([key,'genus']).species.nunique().to_dict()
 d['full_roster']=[rosters[sc].get((i,ge),np.nan) for sc,i,ge in zip(d.scale,d.i,d.genus)]
 d['tree_cov']=d.roster/d.full_roster;assert d.tree_cov.between(0,1).all()
 d[['tree','gate','scale','panel','i','genus','full_roster','roster','tree_cov']].to_csv(O/'coverage221.csv.gz',index=False)
 def add(tag,d,ys,xs,inter=[],weight='pair',within=False):
  r,m=fit(d,ys,xs,inter,weight,within);models[tag]=r
  if m:mom[tag]=m
 # Use sampled strict endemic internal-node density and all sampled node density.
 for c in ['branch','strict_branch','clim_BM','clim_OU3','clim_OU10','clim_OU30','guild_BM','guild_OU3','guild_OU10','guild_OU30','flower_change_per_time']:
  if c in d:d[c+'_r']=np.log1p(10*d[c])
 d['logn']=np.log(d.n);d['logage']=np.log(d.age);d['oceanic']=d.origin.eq('oceanic').astype(float)
 for (tree,gate,scale,panel),z in d.groupby(['tree','gate','scale','panel']):
  # primary >=3 tips; >=5 sensitivity, same roster fixed within each model
  for ori,q in [('all',z),('oceanic',z[z.origin.eq('oceanic')])]:
   if q.empty:continue
   tag=f'{tree}/{gate}/{scale}/{panel}/{ori}'
   cols=['branch','strict_branch','strict_frac','age']+(['clim_BM','clim_OU10'] if panel!='guild' else [])+(['guild_BM','guild_OU10'] if panel in ['guild','joint','joint2'] else [])
   ss=q.groupby(['block','pair'])[cols].mean().groupby('block').mean()
   summ[tag]={'support':support(q),'tips_median':float(q.n.median()),'mean_coverage':float(q.coverage.mean()),'mean_tree_coverage':float(q.tree_cov.mean()),'strict_events_positive':int(q.strict_events.gt(0).sum()),'strict_tip_positive':int(q.strict_n.gt(0).sum()),'arch_means':{k:float(ss[k].mean()) for k in cols},'n5':int(q.n.ge(5).sum())}
   # Preselected primary BM and OU10. OU3/30 for main primary tree, full geo sensitivity.
   meth=['BM','OU10']
   if tree=='GBOTB' and gate==500 and panel in ['climate','joint2']:meth+=['OU3','OU30']
   for model in meth:
    ys=['strict_branch_r','branch_r']
    if panel!='guild':ys+=['clim_'+model+'_r']
    if panel in ['guild','joint','joint2']:ys+=['guild_'+model+'_r']
    if panel=='flower':ys+=['flower_change_per_time_r']
    geo=['area','outer','frag250','het','abs_lat','coverage','tree_cov','logn','logage']+(['nearest'] if scale=='arch' else [])
    if ori=='all':geo+=['oceanic']
    if panel!='guild':geo+=['cells']
    if panel in ['guild','joint','joint2']:geo+=['degree']
    f=q.dropna(subset=['fd','poolrich','poollinks']+geo+ys)
    add(tag+'/'+model+'/geo',q,ys,geo)
    add(tag+'/'+model+'/shared_geo',f,ys,geo)
    tt=geo+['fd','poolrich','poollinks'];add(tag+'/'+model+'/FD',f,ys,tt)
    if panel in ['guild','joint','joint2']:
     add(tag+'/'+model+'/branch_geo',q,ys[1:],geo)
     add(tag+'/'+model+'/branch_FD',f,ys[1:],tt)
     light=['area','outer','frag250','het','logage','logn','fd','poolrich']
     add(tag+'/'+model+'/branch_FD_light',q,ys[1:],light)
    # primary robust condition / geo sensitivity; every chosen model common carrier
    if tree=='GBOTB' and gate==500 and model in ['BM','OU10']:
     g2=['frag500' if x=='frag250' else x for x in geo]
     add(tag+'/'+model+'/geo500',q,ys,g2)
     add(tag+'/'+model+'/geo_without_age_n',q,ys,[x for x in geo if x not in ('logage','logn')])
     add(tag+'/'+model+'/FD500',f,ys,g2+['fd','poolrich','poollinks'])
     add(tag+'/'+model+'/FD_interaction',f,ys,tt,[('fd','frag250')])
     add(tag+'/'+model+'/geo_n5',q[q.n.ge(5)],ys,geo)
     add(tag+'/'+model+'/FD_n5',f[f.n.ge(5)],ys,tt)
     if scale=='island':
      add(tag+'/'+model+'/geo_within_arch',q,ys,[x for x in geo if x!='oceanic'],within=True)
      add(tag+'/'+model+'/FD_within_arch',f,ys,[x for x in tt if x!='oceanic'],within=True)
   print(tag,summ[tag]['support'],flush=True)
 # Age-adjusted pair comparisons on identical congener pairs; not evolutionary rate fits.
 p['strictR']=p.strict.astype(float).where(p.strict_known);p['disjointR']=p.disjoint.astype(float);p['flowerR']=p.color_symmetry;p['climateR']=p.climate_res;p['guildR']=p.guild;p['logage']=np.log(p.tree_age);p['pair']=p.island_id;p['oceanic']=p.origin.eq('oceanic').astype(float)
 for (tr,pan),z in p.groupby(['tree','panel']):
  for ori,q in [('all',z),('oceanic',z[z.origin.eq('oceanic')])]:
   for scale,w in [('within',q[q.between.eq(0)]),('between',q[q.between.eq(1)])]:
    for sub,u in [('allpairs',w),('sisters',w[w.actual_tree_sister])]:
     if u.empty:continue
     tag=f'pair/{tr}/{pan}/{ori}/{scale}/{sub}'
     # joint age-qualified climate, flower and direct guild where available
     yy=['strictR','flowerR','climateR']+(['disjointR'] if scale=='between' else [])+(['guildR'] if pan=='direct' else [])
     xx=['logage','area','fragment','climate_heterogeneity','outer_gap','nearest_island','log_cells']+(['log_distance'] if scale=='between' else [])+(['oceanic'] if ori=='all' else [])
     if pan=='direct':xx+=['log_degree','log_degree_imbalance']
     for label,ys in [('joint',yy),('visitor',['strictR','guildR']+(['disjointR'] if scale=='between' else []))] if pan=='direct' else [('joint',yy)]:
      tt=[x for x in xx if label!='visitor' or x!='log_cells']
      for mod,terms in [('geo',tt),('FD',tt+['fd','pool_log_visitors']+(['pool_guild_gap'] if pan=='direct' and scale=='between' else []))]:
       z0=u.dropna(subset=ys+terms)
       # average only after the exact common-complete species pair selection.
       v=z0.groupby(['block','origin','genus','pair','i','j'],as_index=False)[ys+terms].mean()
       add(tag+'/'+label+'/'+mod,v,ys,terms)
       summ[tag+'/'+label+'/'+mod]={'raw_pairs':len(z0),'unique_species_pairs':len({tuple(sorted(x)) for x in zip(z0.sa,z0.sb)}),'support':support(v),'median_age_Ma':float(z0.tree_age.median()) if len(z0) else None}
   print(tr,pan,ori,'pair models',len(models),flush=True)
 out={'receipt':rec,'summaries':summ,'models':models,'moments':mom}
 (O/'result221.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':')).encode(),mtime=0));print('fits',len(mom),'attempts',len(models),flush=True)
if __name__=='__main__':main()
