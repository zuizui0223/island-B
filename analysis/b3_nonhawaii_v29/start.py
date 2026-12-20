import pandas as pd,numpy as np,zipfile,pickle
from pathlib import Path
z=zipfile.ZipFile(next(Path('.').glob('island_chapter1*zip')))
def read(k):
 p=next(x for x in z.namelist() if x.endswith('/'+k))
 return pd.read_csv(z.open(p),compression='gzip' if p.endswith('.gz') else None,low_memory=False)
l=read('direct_species_trait_ledger.csv.gz')
traits=['flower_primary_color','floral_form','floral_symmetry']
d=l[l.trait_name.isin(traits)&l.quality.isin(['medium','high'])&l.normalized_value.notna()&~l.normalized_value.str.contains('|',regex=False,na=False)].pivot(index='accepted_species',columns='trait_name',values='normalized_value')[traits].dropna()
geo=read('all_island_observation_support.csv.gz').set_index('island_id')
geo=geo.join(read('island_tdwg_l3_mapping.csv').set_index('island_id'))
f=read('chapter1_status_flora.csv.gz')
f=f[f.accepted_species.isin(d.index)].copy()
q=f.island_id.value_counts()
geo=geo[(geo.analysis_regime=='tropical')&geo.index.isin(q[q>=30].index)]
f=f[f.island_id.isin(geo.index)]
src=read('island_source_assignments.csv.gz').query('source_mode=="geo_k5" and source_rank<=5')
src=src[src.island_id.isin(geo.index)]
g=pd.read_csv('gift_mainland_native_candidate_lists.csv')
print(len(d),len(geo),len(f),src.entity_ID.nunique(),len(set(src.entity_ID)-set(g.entity_ID)))
g=g[g.entity_ID.isin(src.entity_ID)]
print(g.groupby(['native_indicated','restricted','suit_geo','taxon_ID']).size())
print(g.groupby('entity_ID').size().value_counts())
print(geo.tdwg_l3_code.value_counts().head(14))
g.to_csv('v29/lists.csv',index=False)
pickle.dump((d,geo,f,src),open('v29/data.pkl','wb'))
