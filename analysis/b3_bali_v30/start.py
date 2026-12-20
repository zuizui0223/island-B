import pandas as pd,numpy as np,pickle,zipfile
from pathlib import Path
d,geo,_,src=pickle.load(open('v29/data.pkl','rb'))
i,=geo[geo.island_longitude.between(115.12,115.14)&geo.island_latitude.between(-8.37,-8.36)].index
z=zipfile.ZipFile(next(Path('.').glob('island_chapter1*zip')))
s=pd.read_csv(z.open(next(k for k in z.namelist() if k.endswith('/island_source_assignments.csv.gz'))),compression='gzip')
s=s[s.island_id==i].sort_values(['source_mode','source_rank'])
g=pd.read_csv('gift_mainland_native_candidate_lists.csv')
print(s.groupby('source_mode').size())
g=g[g.entity_ID.isin(s.entity_ID)]
print(g.drop_duplicates('entity_ID')[['entity_ID','geo_entity']].to_string(index=False))
print(set(s.entity_ID)-set(g.entity_ID))
g.to_csv('v30/lists.csv',index=False)
s.to_csv('v30/sources.csv',index=False)
q=pd.read_csv('v29/events.csv');q=q[(q.island==i)&(q.tree=='ALLMB')]
print(q[['mode','target','species','label','dist','mapped']].drop_duplicates().to_string(index=False)[:1350])
