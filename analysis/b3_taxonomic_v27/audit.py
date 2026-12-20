from pathlib import Path
import zipfile,numpy as np,pandas as pd,json
z=zipfile.ZipFile(next(Path('.').glob('island_chapter1*zip')))
def read(k):
 return pd.read_csv(z.open(next(s for s in z.namelist() if s.endswith('/'+k+'.csv.gz'))),compression='gzip',low_memory=False)
a=pd.read_csv('v26/counts.csv')
ids=a[~a.region.isin(['MOL','PHI'])].island.unique()
f=read('chapter1_status_flora')
f=f[f.island_id.isin(ids)&f.origin_status.isin(['native','introduced'])&~f.status_conflict].copy()
print(f.groupby(['island_id','origin_status']).size().unstack().values,flush=True)
l=read('chapter1_trait_ledger_all_analysis')
print(l.evidence_scope.value_counts(),flush=True)
t=l[l.trait_name.isin(['flower_primary_color','floral_form','floral_symmetry'])&l.quality.isin(['medium','high'])&l.evidence_scope.eq('direct')&l.normalized_value.notna()]
known=set(t.groupby('accepted_species').trait_name.nunique().loc[lambda x:x==3].index)
print(len(known),flush=True)
d=pd.read_csv(zipfile.ZipFile('v27/wcvp.zip').open('wcvp_names.csv'),sep='|',dtype=str,usecols='plant_name_id accepted_plant_name_id taxon_name family genus taxon_rank taxon_status'.split())
d=d[d.taxon_rank=='Species']
acc=d[d.taxon_status=='Accepted'].set_index('plant_name_id')
d=d[d.accepted_plant_name_id.isin(acc.index)&d.taxon_name.isin(known|set(f.accepted_species))]
d=d[d.groupby('taxon_name').accepted_plant_name_id.transform('nunique')==1]
lookup=d.set_index('taxon_name').accepted_plant_name_id.to_dict()
K={lookup.get(x) for x in known}-{None}
f['id']=f.accepted_species.map(lookup)
f=f.dropna(subset=['id']).drop_duplicates(['island_id','id','origin_status'])
f=f[f.groupby(['island_id','id']).origin_status.transform('nunique')==1]
a=acc.loc[f.id.unique(),['family','genus']].dropna()
a=a[a.family.isin(acc.loc[list(K)].family)]
a['covered']=a.index.isin(K)
a['pattern']=f.groupby('id').origin_status.agg(lambda r:','.join(sorted(set(r))))
a['frequency']=f.groupby('id').size()
a['where']=f.groupby('id').island_id.agg(lambda s:','.join(sorted(set(s))))
a.to_csv('v27/private.csv')
print(a.groupby('pattern').covered.agg(['size','sum','mean']))
