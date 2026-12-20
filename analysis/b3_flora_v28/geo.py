import pandas as pd,numpy as np,zipfile
z=zipfile.ZipFile('v27/wcvp.zip')
d=pd.read_csv(z.open('wcvp_names.csv'),sep='|',dtype=str,usecols='plant_name_id accepted_plant_name_id taxon_name taxon_rank taxon_status'.split())
d=d[d.taxon_rank=='Species']
acc=d[d.taxon_status=='Accepted'].set_index('plant_name_id')
d=d[d.accepted_plant_name_id.isin(acc.index)]
d=d[d.groupby('taxon_name').accepted_plant_name_id.transform('nunique')==1]
l=pd.read_csv('v28/dir.gz',low_memory=False)
s=set(l.accepted_species)|set(pd.read_csv('v28/flora.csv').accepted_species)
d=d[d.taxon_name.isin(s)].drop_duplicates('taxon_name').set_index('taxon_name').accepted_plant_name_id
x=pd.read_csv(z.open('wcvp_distribution.csv'),sep='|',dtype=str,usecols=['plant_name_id','area_code_l3','introduced','extinct','location_doubtful'])
x=x[x.plant_name_id.isin(d)&x.extinct.eq('0')&x.location_doubtful.eq('0')&x.introduced.eq('0')]
areas=x.groupby('plant_name_id').area_code_l3.agg(lambda a:' '.join(sorted(set(a))))
pd.DataFrame({'id':d,'native':d.map(areas),'accepted':d.map(acc.taxon_name)}).to_csv('v28/geo.csv')
