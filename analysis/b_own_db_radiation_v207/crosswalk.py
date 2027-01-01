"""Within original B polygon plus independent area concordance, no nearest
matching, no transfer from a group to constituent islands. Only covariates.
Compare two publications using a related GIFT source (not independent data).
Primary origin uses Röble et al.'s manually reviewed island type; broad GIFT
classification is retained separately, even where the two disagree.
"""
import pathlib,sys,json,hashlib,re
import numpy as np,pandas as pd
P=pathlib.Path(__file__).resolve().parents[2]/'private_inputs';O=P/'v207_owner';O.mkdir(exist_ok=True)
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v193'))
from point_join import exact_points
POLY=P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'
files={'gift':P/'v207_extra/Island_data.csv','sar':P/'v207_sources/SAR/Data/data_global_SAR.csv','manual':P/'v207_extra/41467_2024_51556_MOESM6_ESM.xlsx'}
geo=pd.read_csv(P/'corrected_geo.csv',usecols=['island_id','area_km2'])
assert not geo.island_id.duplicated().any()
# The same published group name can otherwise masquerade as a single island
# when its largest component dominates total area. Exclude explicit plurals
# and named two-island units, not comma-separated named island + region.
def groupname(s):
 x=str(s).strip()
 return bool(re.search(r'\b(archipelago|islands)\s*(\([^)]*\))?$',x,re.I) and ',' not in x) or x in ['Trinidad and Tobago','Antigua and Barbuda','Saint Kitts and Nevis','Sao Tome and Principe','São Tomé and Príncipe']
def match(name):
 f=files[name]
 if name=='manual':
  d=pd.read_excel(f,usecols=['entity_ID','entity_class','geo_entity','longitude','latitude','area','island_type','geology','geology_ref','age_Ma','age_ref','archipelago'])
  d['category']=np.where(d.island_type.eq('oceanic'),'oceanic',np.where(d.island_type.eq('continental'),np.where(d.geology.eq('shelf'),'shelf',np.where(d.geology.eq('fragment'),'fragment','continental_other')),None))
 else:
  cols=['entity_class','geo_entity','longitude','latitude','area']+(['island_category','archipelago','suit_geo'] if name=='gift' else ['category','archipelago_name'])
  d=pd.read_csv(f,usecols=cols)
  if name=='gift':
   d=d[d.suit_geo.eq(1)].rename(columns={'island_category':'category'})
  else:d=d.rename(columns={'archipelago_name':'archipelago'})
  d['category']=d.category.replace({'continental':'shelf'})
  d['geology']=None;d['geology_ref']=None;d['age_Ma']=np.nan;d['age_ref']=None
 n=len(d);d=d[d.entity_class.eq('Island')].dropna(subset=['category','latitude','longitude','area']);d=d[d.category.isin(['oceanic','shelf','fragment','continental_other'])];d=d[d.area.gt(0)&d.latitude.between(-90,90)&d.longitude.between(-180,180)].reset_index(drop=True)
 d['point_id']=d.index.astype(str)
 d['explicit_group_name']=d.geo_entity.map(groupname)
 j=exact_points(d[['point_id','latitude','longitude']],POLY);a=d.merge(j,on='point_id',validate='one_to_one').merge(geo,on='island_id',validate='many_to_one');a['ratio']=a.area/a.area_km2
 # Geometry match and area agreement both required, any duplicate ambiguity excluded.
 b=a[a.ratio.between(2/3,1.5)&~a.explicit_group_name].copy()
 dups=b.groupby('island_id').size(); b=b[~b.island_id.isin(dups[dups.gt(1)].index)]
 b['strict_area']=b.ratio.between(.8,1.25).astype(int)
 keep=['island_id','geo_entity','category','archipelago','ratio','strict_area','geology','geology_ref','age_Ma','age_ref']
 b=b[keep];b.to_csv(O/(name+'_matched.csv'),index=False)
 return b,dict(input_rows=n,eligible_individuals=len(d),inside=len(a),area_pass=int(a.ratio.between(2/3,1.5).sum()),explicit_group_rejected=int((a.ratio.between(2/3,1.5)&a.explicit_group_name).sum()),duplicate_islands_rejected=int(dups.gt(1).sum()),matched=len(b),categories=b.category.value_counts().to_dict(),sha256=hashlib.sha256(f.read_bytes()).hexdigest())
def main():
 d={};receipt={}
 for name in files:d[name],receipt[name]=match(name)
 c=d['gift'].add_prefix('gift_').rename(columns={'gift_island_id':'island_id'}).merge(d['manual'].add_prefix('manual_').rename(columns={'manual_island_id':'island_id'}),on='island_id',how='outer',validate='one_to_one').merge(d['sar'].add_prefix('sar_').rename(columns={'sar_island_id':'island_id'}),on='island_id',how='outer',validate='one_to_one')
 c['origin_gift']=c.gift_category.combine_first(c.sar_category);c['origin_manual']=c.manual_category
 m=c.origin_manual;g=c.origin_gift;both=m.notna()&g.notna();disagree=both & m.eq('oceanic').ne(g.eq('oceanic'))
 c['disagree']=disagree.astype(int);c['origin_agree']=m.where(both&~disagree)
 c['origin_combined']=m.combine_first(g);c['origin']=m
 c['source_count']=(m.notna().astype(int)+g.notna().astype(int))
 c['strict_area']=c.manual_strict_area.fillna(c.gift_strict_area).fillna(c.sar_strict_area).fillna(0).astype(int)
 c['age_Ma']=pd.to_numeric(c.manual_age_Ma,errors='coerce').where(m.eq('oceanic'))
 # LGM disconnection is only a sensitivity filter, not an origin assignment.
 hist=pd.read_csv(P/'v155_past_matched.csv');c=c.merge(hist,on='island_id',how='left',validate='one_to_one')
 c['origin_manual_LGM']=m.where(~m.eq('oceanic')|c.no_lgm_connection.eq(1))
 c['origin_gift_LGM']=g.where(~g.eq('oceanic')|c.no_lgm_connection.eq(1))
 # Explicit documented geology agrees with origin; untyped/manual ambiguous
 # cases are retained in primary but excluded here. No inference from climate.
 c['origin_documented']=m.where(c.manual_geology.notna() & c.manual_geology_ref.notna() & (~m.eq('oceanic')|c.manual_geology.isin(['volcanic','floor','atoll','floor/volcanic','atoll/volcanic'])))
 c['archipelago']=c.manual_archipelago.combine_first(c.gift_archipelago).combine_first(c.sar_archipelago)
 c['geo_entity']=c.manual_geo_entity.combine_first(c.gift_geo_entity).combine_first(c.sar_geo_entity)
 # Do not include source biodiversity outcomes or raw coordinates.
 c.drop(columns=['no_lgm_connection']).to_csv(O/'origin_crosswalk.csv',index=False)
 z=pd.read_csv(P/'v206_owner/history_carrier.csv.gz',usecols=['island_id','panel']).drop_duplicates()
 s=z.merge(c,on='island_id',how='left',validate='many_to_one')
 receipt['source_overlap']={'both':int(both.sum()),'binary_disagreement':int(disagree.sum()),'agree':int((both&~disagree).sum())}
 receipt['coverage']={}
 labs=['origin_manual','origin_gift','origin_combined','origin_agree','origin_documented','origin_manual_LGM','origin_gift_LGM']
 for panel,q in s.groupby('panel'):
  receipt['coverage'][panel]={'total':len(q),**{l:q[l].value_counts().to_dict() for l in labs},'oceanic_age':int(q.age_Ma.notna().sum())}
 receipt['disagreement_categories']=pd.crosstab(c.origin_gift,c.origin_manual).to_dict()
 (O/'crosswalk_receipt.json').write_text(json.dumps(receipt,indent=2))
 print(json.dumps(receipt,indent=2)[:16000]);print('Disagreements on climate carrier:')
 print(s[s.panel.eq('climate')&s.disagree.eq(1)][['geo_entity','origin_gift','origin_manual','manual_geology','manual_geology_ref']].to_string(index=False))
if __name__=='__main__':main()
