import pandas as pd,pickle,zipfile
d,*_=pickle.load(open('v29/data.pkl','rb'))
m,*_=pickle.load(open('v29/m_private.pkl','rb'))
l=pd.read_csv('v28/dir.gz',low_memory=False);l=l[l.accepted_species.isin(d.index)]
a=d.join(l[l.trait_name.isin(['inflorescence_display','tube_depth_class'])].pivot(index='accepted_species',columns='trait_name',values='normalized_value'))
a['genus']=a.index.str.split().str[0]
w=pd.read_csv(zipfile.ZipFile('v27/wcvp.zip').open('wcvp_names.csv'),sep='|',dtype=str,usecols=['family','plant_name_id','genus'])
a['family']=a.index.map(m).map(w.set_index('plant_name_id').family)
g=w.drop_duplicates(['genus','family']).drop_duplicates('genus',keep=False).set_index('genus').family
a['family']=a.family.fillna(a.genus.map(g))
print(a[a.family.isna()].index)
a.to_csv('v32/base.csv')
for f,h in a.groupby('family'):print(f,len(h),' '.join(h.genus.unique()))
