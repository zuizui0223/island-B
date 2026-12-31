"""Independent source published network-level metrics, not raw interaction identities.
Join full quantitative surveys to the fixed native-island geography; distinguish
site-level ecological relationships from sister-pair geographic outcomes.
"""
import argparse,hashlib,json,pathlib,sys,gzip
import pandas as pd,numpy as np
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v161'))
from parse_sources import points
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v179'))
from fit import fit,BASE,eff,holm
def z(a):
 return (a-a.mean())/a.std(ddof=0) if a.std(ddof=0)>1e-10 else np.nan
def main(p,o):
 q=p/'v183_specialization';f=q/'1_model_data.csv';g=q/'3_specieslevel_model_data.csv'
 for path,sha in [(f,'dd42968f28341235044d90124055f989edbdb8d267affc48128fbb343245c112'),(g,'1d34a131f46c15829ada48e45d802094469996f3daaacc64f5972d10def0a4b9')]:assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
 D=pd.read_csv(f);S=pd.read_csv(g);assert D.pooled_network.is_unique and len(D)==752
 v=S[S.guild.eq('visitor')][['pooled_network','functional_group','fg_richness','d_mean','n_polls']].drop_duplicates()
 # The same group may appear as n_fg=1 or 2 in source; collapse only exact
 # duplicate group summaries, exclude unresolved discordance.
 conflict=v.groupby(['pooled_network','functional_group']).fg_richness.nunique()
 bad=set(conflict[conflict.gt(1)].index.get_level_values(0))
 v=v[~v.pooled_network.isin(bad)].drop_duplicates(['pooled_network','functional_group','fg_richness'])
 plant=S[S.guild.eq('plant')][['pooled_network','d_mean','n_plants','n_polls']].drop_duplicates()
 assert plant.pooled_network.is_unique
 A=v.pivot(index='pooled_network',columns='functional_group',values='fg_richness').fillna(0)
 A=A.join(plant.set_index('pooled_network'))
 gg=[c for c in A if isinstance(c,str) and c not in ['d_mean','n_plants','n_polls']]
 A['classified']=A[gg].sum(axis=1);A['guild_n']=(A[gg]>0).sum(axis=1)
 A['FD']=1-(A[gg]*(A[gg]-1)).sum(axis=1)/(A.classified*(A.classified-1))
 A['dominance']=A[gg].max(axis=1)/A.classified
 # Entire network coverage must reconcile identified visitor group counts.
 A=A[A.classified.eq(A.n_polls)&A.n_polls.ge(5)&A.n_plants.ge(2)]
 A=A.reset_index()
 d=D.merge(A,on='pooled_network',validate='one_to_one')
 d=d[d.qual_quant.eq('quantitative')&d.latitude.between(-90,90)&d.longitude.between(-180,180)]
 d=d[d['Estimate.SC'].ge(.7)&d.H2.between(0,1)&d.d_mean.between(0,1)]
 # Public study metadata labels Ballantyne_Israel as Israel but the two
 # published coordinates are in Ireland; reject location conflict, not reroute.
 badloc=d['dataset_id.x'].eq('F_0182_Ballantyne_Israel')
 rejected_location=int(badloc.sum())
 matched=points(d[~badloc],str(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'))
 geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
 geom=geo[['island_id','spatial_block','log_island_area_km2','log_distance_to_continent_km','abs_latitude','climate_pc1','climate_pc2']].rename(columns={'abs_latitude':'abs_latitude_db'})
 matched=matched.merge(geom,on='island_id',validate='many_to_one').rename(columns={'dataset_id.x':'study','d_mean':'plant_specialization'})
 matched['log_plants']=np.log1p(matched.n_plants);matched['log_polls']=np.log1p(matched.n_polls)
 matched['coverage']=matched['Estimate.SC']
 matched['full']=matched.inte_subtype.eq('full')
 matched.to_csv(p/'v183_specialization_island_networks.csv.gz',index=False)
 rec={'source_archive':json.loads((q/'receipt.json').read_text())['archive'],'complete_quantitative_networks':len(D),'valid_group_reconciled':len(A),'coverage_qualified_global':len(d),'island_networks':len(matched),'islands':matched.island_id.nunique(),'studies':matched.study.nunique(),'full_networks':int(matched.full.sum()),'full_islands':matched.loc[matched.full,'island_id'].nunique(),'full_studies':matched.loc[matched.full,'study'].nunique(),'group_count_classes':gg,'source_location_conflicts_excluded':rejected_location,'raw_edges_available':False,'scope':'published aggregate network metrics; focal genus cannot be excluded','support':{},'models':{}}
 pairs=pd.read_csv(p/'v182_af_coded_pairs.csv.gz');assert len(pairs)==5424
 rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])];Z=linkage(pdist(xyz),method='complete')
 results={};mom={};decomps=[];family={}
 def add(k,w,y,x,it=(),scale=True,fam=None,term=None):
  m,r=fit(w,y,list(dict.fromkeys(x)),it,'row',scale);results[k]=r
  if m is not None:
   mom[k]=m
   if fam:family.setdefault(fam,[]).append([k,term])
 # Published metrics first aggregated equally across studies within island,
 # then across islands within regions. Different scope from prior native-only
 # leave-genus-out links, never pool measures as identical.
 cov=['FD','H2','plant_specialization','dominance','log_plants','log_polls','coverage','full']
 rows=[]
 for mode in ['full','all_quantitative']:
  a=matched[matched.full] if mode=='full' else matched
  isl=a.groupby(['island_id','study'])[cov].mean().groupby('island_id').mean().reset_index()
  for dist in [250,500]:
   reg=geo.set_index('island_id').assign(region=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')).region.map(lambda x:f'{dist}:{x}')
   w=a.assign(region=a.island_id.map(reg));idx=isl.assign(region=isl.island_id.map(reg))
   h=idx.groupby('region')[cov].mean();h['n_measured_islands']=idx.groupby('region').island_id.nunique();h['n_source_studies']=w.groupby('region').study.nunique()
   h=h.rename(columns={k:'observed_'+k for k in cov}).reset_index()
   h['protocol']='range'+str(dist);h['scope']=mode;rows.append(h)
   dd=pairs[pairs.protocol.eq('range'+str(dist))&pairs.feasible_width.gt(0)].merge(h,on=['region','protocol'],how='inner')
   rec['support'][mode+'/'+str(dist)]={'pair_rows':len(dd),'regions':dd.region.nunique(),'blocks':dd.block.nunique(),'unique_pairs':dd.pair_key.nunique(),'source_regions':len(h),'focal_color_rows':int(dd.flower_color_augmented.notna().sum()),'multi_island_rows':int(dd.n_measured_islands.ge(2).sum())}
   # One sampled island only is not regional composition. Primary regional
   # contrast requires >=2 observed islands, ≥8 blocks per existing fit gate.
   dd=dd[dd.n_measured_islands.ge(2)].copy()
   core=BASE+['n_islands','min_occupancy','max_occupancy','observed_FD','observed_H2','observed_plant_specialization','observed_log_plants','observed_log_polls','observed_coverage','n_measured_islands','n_source_studies','assurance_rank','assurance_rank_n']
   for ax in ['flower_color_augmented','global_guild','climate_union']:
    xx=core+eff(ax)
    b=dd.replace([np.inf,-np.inf],np.nan).dropna(subset=xx+[ax,'excess_weighted']).copy()
    b['geo']=z(b.excess_weighted);b['niche']=z(np.log1p(b[ax]/.01) if ax=='climate_union' else b[ax]);b['contrast']=b.geo-b.niche
    keys=[mode+'/'+str(dist)+'/'+ax+'/'+y for y in ['geo','niche','contrast']]
    for k,y in zip(keys,['geo','niche','contrast']):
     add(k,b,y,xx,[('observed_FD','assurance_rank')],False,'regional' if mode=='full' and y=='contrast' else None,'observed_FD:assurance_rank')
    if all(k in mom for k in keys):decomps.append(keys)
 # Study and island aggregation for local ecology. Use study and geographic
 # blocks as clusters in generic fitter; study is the second cluster, not genus.
 # Outcomes are measured H2 and plant mean d', not a speciation proxy.
 for mode in ['full','all_quantitative']:
  a=matched[matched.full] if mode=='full' else matched
  b=a.groupby(['island_id','study','spatial_block'],as_index=False)[cov+['log_island_area_km2','log_distance_to_continent_km','abs_latitude_db','climate_pc1','climate_pc2']].mean()
  b=b.rename(columns={'spatial_block':'block','study':'genus','island_id':'region'})
  b['pair_key']=b.region;b['disjoint']=0
  x=['FD','log_plants','log_polls','coverage','log_island_area_km2','log_distance_to_continent_km','abs_latitude_db','climate_pc1','climate_pc2']
  for y in ['H2','plant_specialization']:add('ecology/'+mode+'/'+y,b,y,x,(),True,'ecology' if mode=='full' else None,'FD')
 for fam,items in family.items():
  for k,val in holm({key+'|'+t:results[key]['coefficients'][t]['p'] for key,t in items}).items():
   kk,t=k.split('|');results[kk]['coefficients'][t]['holm']=val
 rec['models']={'attempted':len(results),'fitted':len(mom)};rec['decompositions']=decomps;rec['holm_families']=family
 pd.concat(rows).to_csv(p/'v183_specialization_region_context.csv.gz',index=False)
 # Aggregate-only public Git output.
 (o/'specialization_receipt.json').write_text(json.dumps(rec,indent=2,default=lambda x:x.item(),allow_nan=False))
 for kind,table in [('spec_results',results),('spec_moments',mom)]:
  (o/(kind+'.json.gz')).write_bytes(gzip.compress(json.dumps(table,allow_nan=False,separators=(',',':')).encode(),mtime=0))
 print(json.dumps(rec,indent=2,default=lambda x:x.item()))
 for k,r in results.items():
  if k.endswith('/contrast') or k.startswith('ecology'):
   term='FD' if k.startswith('ecology') else 'observed_FD:assurance_rank'
   print(k,r['n'],r['blocks'],r['status'],r.get('coefficients',{}).get(term))
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);args=a.parse_args();main(args.private,args.out)
