from pathlib import Path
import pandas as pd,zipfile,numpy as np
z=zipfile.ZipFile(next(Path('.').glob('island_chapter1*zip')))
def read(k):return pd.read_csv(z.open(next(s for s in z.namelist() if s.endswith('/'+k+'.csv.gz'))),compression='gzip',low_memory=False)
f=read('chapter1_status_flora')
f=f[f.island_id.str.slice(-20).str[:5].isin(['39d93','cd364','cf540']) & f.origin_status.eq('native') & ~f.status_conflict].copy()
f['code']=f.island_id.str.slice(-20).str[:5].map({'39d93':'O','cd364':'M','cf540':'J'})
l=read('direct_species_trait_ledger')
traits=['flower_primary_color','floral_form','floral_symmetry']
t=l[l.trait_name.isin(traits)&l.quality.isin(['medium','high'])&l.resolution_status.eq('resolved')&l.normalized_value.notna()]
d=t.pivot(index='accepted_species',columns='trait_name',values='normalized_value')[traits]
a=d[~d.apply(lambda x:x.str.contains('|',regex=False,na=False)).any(axis=1)].dropna()
print(len(a),len(a.drop_duplicates()))
print(a.groupby(traits).apply(lambda g:g.index.str.split().str[0].nunique()).loc[lambda x:x<=2].to_string())
f=f.join(d,on='accepted_species');print(f.groupby(['code','endemic_status']).size())
f['n']=f[traits].count(axis=1)
f.to_csv('v28/other.csv',index=False)
print(f.query('n==2').groupby('code').size())
