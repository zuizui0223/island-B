"""Numerical source-table/author-summary additions to v217. Keep estimands
separate. Exact existing B geographic entity IDs; never infer pollen flow
from FST nor assign unmeasured visitor species to extraction records.
"""
import pathlib,json
import pandas as pd,numpy as np
from scipy.stats import spearmanr
P=pathlib.Path('private_inputs');O=P/'v218_owner';V=pathlib.Path('v218_work/v217')
g=pd.read_csv(P/'restore_v207/origin_crosswalk.csv')
r=pd.read_csv(P/'island_raster_metrics_v1461.csv.gz')
geo=g[['geo_entity','island_id','origin_manual']].merge(r[['island_id','frag250','frag500','area_km2','elev_p10','elev_p90']],on='island_id',validate='one_to_one').dropna(subset=['geo_entity'])
assert not geo[geo.geo_entity.isin(['Mahe','Nuku Hiva','Tahiti','La Réunion'])].geo_entity.duplicated().any()
def main():
 src=P/'v218_public_tables'
 def table(pmc,number):
  a=json.loads((src/(pmc+'_tables.json')).read_text());return next(x['rows'] for x in a if x['label'].lower().rstrip('.')=='table '+str(number))
 # New nuclear SNP case: 10 populations explicitly all on Hainan, 45
 # upper-triangular estimates. Different study/marker from old global SSR.
 h=table('PMC11408178',2);names=h[0][1:];hp=[]
 for row in h[1:]:
  for name,val in zip(names,row[1:]):
   if val:hp.append(dict(species='Hopea hainanensis',island='Hainan',pop_a=row[0],pop_b=name,fst=float(val),source='PMC11408178 Table 2'))
 assert len(hp)==45 and len({tuple(sorted((x['pop_a'],x['pop_b']))) for x in hp})==45
 pd.DataFrame(hp).to_csv(O/'hopea_pairs.csv',index=False)
 # Hawaiian koa island pair FST. Island labels independently match exact B
 # Hawaiian entity crosswalk; inferred genetic-cluster rows not used.
 h=table('PMC5775490',2);names=h[0][1:];m={'Hawaii':"Hawai'i Island",'Oahu':"O'ahu Island (incl. Mokoli'i Islet)",'Kauai':"Kaua'i Island",'Maui':'Maui Island'}
 ap=[]
 for row in h[1:5]:
  for name,val in zip(names,row[1:]):
   if val not in ('','–','-'):ap.append(dict(species='Acacia koa',island_a=m[row[0]],island_b=m[name],fst=float(val),source='PMC5775490 Table 2'))
 assert len(ap)==6
 aq=pd.DataFrame(ap)
 for c in ['a','b']:
  aq=aq.merge(geo[['geo_entity','island_id','frag250','frag500','area_km2']].rename(columns={'geo_entity':'island_'+c, 'island_id':'island_id_'+c,'frag250':'frag250_'+c,'frag500':'frag500_'+c,'area_km2':'area_km2_'+c}),on='island_'+c,validate='many_to_one')
 assert len(aq)==6
 aq.to_csv(O/'acacia_between_islands.csv',index=False)
 # Andaman study contains measured pairwise distances and FST but several
 # locality labels cannot yet be assigned uniquely to B polygons.
 h=table('PMC12614096',2);names=h[0][1:];kp=[]
 for i,row in enumerate(h[1:]):
  for j in range(i):
   kp.append(dict(species='Korthalsia rogersii',population_a=names[i],population_b=names[j],fst=float(row[j+1].rstrip('*')),distance= float(h[j+1][i+1]),source='PMC12614096 Table 2'))
 assert len(kp)==21
 pd.DataFrame(kp).to_csv(O/'andaman_pairs_unjoined.csv',index=False)
 # Garot et al. table 2 gives FST for regional genetic groups, and text
 # reports the mean for 32 source populations. These are different estimands.
 coffea=[('NE',[.22]),('NW',[.11,.24]),('E',[.24,.04,.26]),('SW',[.10,.13,.17,.15]),('SE',[.18,.08,.23,.07,.08]),('C',[.17,.09,.16,.12,.13,.13])]
 groups=['W','NE','NW','E','SW','SE','C'];pairs=[]
 for k,(a,vs) in enumerate(coffea,1):
  assert len(vs)==k
  pairs.extend(dict(species='Coffea mauritiana',island='La Réunion',marker='SNP',pop_a=b,pop_b=a,fst=v,scope='regional_genetic_cluster_pair',source='PMC6781115 Table 2') for b,v in zip(groups,vs))
 d=pd.DataFrame(pairs);d.to_csv(O/'coffea_cluster_pairs.csv',index=False)
 rows=[
 dict(species='Hopea hainanensis',geo_entity='Hainan',marker='SNP',metric='mean_pairwise_fst',value=float(np.mean([x['fst'] for x in hp])),n_pop=10,pairs_individually_extracted=45,source='PMC11408178 Table 2'),
 dict(species='Zingiber corallinum',geo_entity='Hainan',marker='ISSR',metric='global_amova_phi_st',value=.917,n_pop=7,pairs_individually_extracted=0,source='PMC6884562 Table 2; selfing species'),
 dict(species='Zingiber nudicarpum',geo_entity='Hainan',marker='ISSR',metric='global_amova_phi_st',value=.653,n_pop=6,pairs_individually_extracted=0,source='PMC6884562 Table 2; outcrossing species'),
 dict(species='Coffea mauritiana',geo_entity='La Réunion',marker='SNP',metric='mean_pairwise_fst',value=.168,n_pop=32,pairs_individually_extracted=0,source='PMC6781115, population differentiation analysis; published mean, Table S4 not individually extracted'),
 dict(species='Coffea mauritiana',geo_entity='La Réunion',marker='SNP',metric='mean_regional_cluster_fst',value=d.fst.mean(),n_pop=7,pairs_individually_extracted=21,source='PMC6781115 Table 2'),
 dict(species='Santalum insulare',geo_entity='Nuku Hiva',marker='SSR',metric='global_amova_fst',value=.22,n_pop=2,pairs_individually_extracted=0,source='PMC3292246 Table 5'),
 dict(species='Santalum insulare',geo_entity='Tahiti',marker='SSR',metric='global_amova_fst',value=.02,n_pop=2,pairs_individually_extracted=0,source='PMC3292246 Table 5'),
 dict(species='Vateriopsis seychellarum',geo_entity='Mahe',marker='SSR',metric='global_fst_adults_natural_only',value=.20,n_pop=None,pairs_individually_extracted=0,source='Finger et al. 2012, Results, genetic differentiation adults'),
 dict(species='Vateriopsis seychellarum',geo_entity='Mahe',marker='SSR',metric='global_fst_juveniles_natural_only',value=.38,n_pop=None,pairs_individually_extracted=0,source='Finger et al. 2012, Results, juveniles')]
 new=pd.DataFrame(rows).merge(geo,on='geo_entity',validate='many_to_one')
 assert len(new)==len(rows) and new.frag250.notna().all()
 new.to_csv(O/'new_genetic_units.csv',index=False)
 old=pd.read_csv(V/'island_species_pair_summary.csv')
 glob=pd.read_csv(V/'island_global_fst_summary.csv').dropna(subset=['island_id'])
 before=pd.concat([old[['species','island_id']],glob[['species','island_id']]]).drop_duplicates()
 after=pd.concat([before,new[['species','island_id']]]).drop_duplicates()
 # Compare pair-mean only (no AMOVA mixing). New Coffea mean is published,
 # carries a separate quality label, avoid equating the 7 inferred clusters.
 p=pd.concat([old[['species','island_id','frag250','frag500','mean_fst']],new[new.metric.eq('mean_pairwise_fst')][['species','island_id','frag250','frag500','value']].rename(columns={'value':'mean_fst'})])
 obs=pd.read_csv(V/'observations_terrain.csv')
 # Candidate long-distance events for Vateriopsis were disputed by authors;
 # record apparent maximum fraction and do not label proven pollen transfers.
 pollen=obs[obs.metric.str.contains('paternity_distance')][['plant','island_id']].rename(columns={'plant':'species'}).dropna().drop_duplicates()
 v=new[new.species.eq('Vateriopsis seychellarum')][['species','island_id']].drop_duplicates()
 pollen2=pd.concat([pollen,v]).drop_duplicates()
 overlap=after.merge(pollen2,on=['species','island_id'])
 out=dict(hopea_new_pairs=len(hp),hopea_pairmean=float(np.mean([x['fst'] for x in hp])),hawaiian_acacia_between_pairs=len(aq),hawaiian_acacia_mean=float(aq.fst.mean()),andaman_unjoined_pairs=len(kp),andaman_distance_fst_rank=float(spearmanr([x['distance'] for x in kp],[x['fst'] for x in kp]).statistic),zingiber_selfing_phi_st=.917,zingiber_outcrossing_phi_st=.653, v217_genetic_units=len(before),v218_genetic_units=len(after),v217_species=before.species.nunique(),v218_species=after.species.nunique(),v217_islands=before.island_id.nunique(),v218_islands=after.island_id.nunique(),new_study_units=len(new[['species','island_id']].drop_duplicates()),coffea_explicit_cluster_pairs=len(d),coffea_cluster_mean=float(d.fst.mean()),coffea_reported_source_population_mean=.168,coffea_source_population_n=32,pair_mean_units=len(p),pollen_joint_units=len(overlap),pollen_joint_species=sorted(overlap.species.unique()),vateriopsis={'pollen_lt_50m_fraction':.90,'apparent_between_population_events':3,'assigned_juveniles':216,'apparent_between_fraction':3/216,'assignment_caveat':'authors could not exclude erroneous paternity; exclude rare long-distance assignments as demonstrated flows','selfing':.53,'adult_natural_fst':.20,'juvenile_natural_fst':.38},santalum={'within_nuku_hiva':.22,'within_tahiti':.02,'within_marquesas_among_islands':.23,'within_society_among_islands':.34,'within_austral_among_islands':.66})
 for f in ['frag250','frag500']:
  out[f+'_pairmean_rank']=float(spearmanr(p[f],p.mean_fst).statistic)
  a=p.groupby('island_id').agg(y=('mean_fst','mean'),x=(f,'first'))
  out[f+'_island_rank']=float(spearmanr(a.x,a.y).statistic)
 (O/'genetic218.json').write_text(json.dumps(out,indent=2,allow_nan=False))
 print(new[['species','geo_entity','metric','value','frag250']].to_string(index=False));print(json.dumps(out,indent=2))
if __name__=='__main__':main()
