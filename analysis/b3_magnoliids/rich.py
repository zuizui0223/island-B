from sample import *
import zipfile
Z=sample('ALLMB','MA')
d=pd.read_csv(zipfile.ZipFile('orig.zip').open('fixed/canonical/input/chapter1_status_flora.csv.gz'),compression='gzip',low_memory=False)
d=d[d.island_id.isin(Z.island)].copy()
d['region']=d.island_id.map(Z.groupby('island').region.first())
print(d.groupby(['region','island_id']).origin_status.value_counts().unstack().fillna(0),flush=True)
z=zipfile.ZipFile('v19/wcvp.zip')
f=pd.read_csv(z.open('wcvp_names.csv'),sep='|',dtype=str,usecols=['taxon_name','taxon_rank','taxon_status','plant_name_id','accepted_plant_name_id','family'])
f=f[f.taxon_rank=='Species']
a=f[f.taxon_status=='Accepted'].set_index('plant_name_id').family
f=f[f.accepted_plant_name_id.isin(a.index)&f.taxon_name.isin(d.accepted_species)]
f=f[f.groupby('taxon_name').accepted_plant_name_id.transform('nunique')==1]
d['id']=d.accepted_species.map(dict(zip(f.taxon_name,f.accepted_plant_name_id)))
d['family']=d.id.map(a)
g=pd.read_csv(z.open('wcvp_distribution.csv'),sep='|',dtype=str,usecols=['plant_name_id','area_code_l3','introduced','extinct','location_doubtful'])
g=g[g.plant_name_id.isin(d.id)&g.extinct.eq('0')&g.location_doubtful.eq('0')]
for flag,name in [('0','in_range'),('1','alien')]:
 d[name]=pd.MultiIndex.from_frame(d[['id','region']]).isin(pd.MultiIndex.from_frame(g[g.introduced==flag][['plant_name_id','area_code_l3']]))
d.to_csv('v22/flora_private.csv',index=False)
