import pandas as pd,zipfile,pickle
z=zipfile.ZipFile('v19/wcvp.zip')
extra,complete,boost,rare,main,partial=pickle.load(open('v26/trait_private.pkl','rb'));ids=set(partial.index)|set(pickle.load(open('red_private.pkl','rb'))[0])|set.union(*main.values())
d=pd.read_csv(z.open('wcvp_names.csv'),sep='|',dtype=str,usecols=['plant_name_id','accepted_plant_name_id','taxon_name','taxon_status','taxon_rank','family'])
d=d[d.taxon_rank=='Species']
acc=set(d.loc[d.taxon_status=='Accepted','plant_name_id'])
fam=d[d.taxon_status=="Accepted"].set_index("plant_name_id").family.to_dict();pickle.dump(fam,open("v26/fam.pkl","wb"))
d['name']=d.taxon_name.str.lower()
d=d[d.accepted_plant_name_id.isin(acc)]
d=d[d.groupby('name').accepted_plant_name_id.transform('nunique')==1]
lookup=dict(zip(d.name,d.accepted_plant_name_id))
m={s:lookup.get(s.lower()) for s in ids}
print(len(m),sum(x!=None for x in m.values()))
cl=set(m.values())-{None}
syn={k:v for k,v in lookup.items() if v in cl}
r=pd.read_csv(z.open('wcvp_distribution.csv'),sep='|',dtype=str,usecols=['plant_name_id','area_code_l3','introduced','extinct','location_doubtful'])
print(r.groupby(['introduced','extinct','location_doubtful'],dropna=False).size().head(10))
r=r[r.plant_name_id.isin(cl)&r.extinct.eq('0')&r.location_doubtful.eq('0')&r.introduced.isin(['0','1'])]
w={k:('I' if x[0]=='1' else 'N') for k,x in r.groupby(['plant_name_id','area_code_l3']).introduced.unique().items() if len(x)==1}
pickle.dump((m,syn,w),open('v26/m_private.pkl','wb'))
