from pathlib import Path
import hashlib,re
import pandas as pd,numpy as np
import shapefile
from shapely.geometry import shape,Point
from shapely.strtree import STRtree
from shapely import make_valid
root=Path('v35')
raw=root/'Interaction_data.csv.gz'
assert hashlib.sha256(raw.read_bytes()).hexdigest()=='cde17692dc66946002e19026433d9db429357d28873a369d884941f71131db61'
md=root/'Metadata.csv'
payload=md.read_bytes()
assert hashlib.sha1(b'blob '+str(len(payload)).encode()+b'\0'+payload).hexdigest()=='f9708e2f2b142ab2437a8be9d16e33aaefdef0ed'
meta=pd.read_csv(md,dtype=str)
# FD's conservative source linkage via DOI and ORCID tokens.
parent={s:s for s in meta.Study_id.unique()}
def find(s):
 while parent[s]!=s:s=parent[s]
 return s
tok={}
for s,sub in meta.groupby('Study_id'):
 for col in ['DOI','Orcids']:
  for value in sub[col].dropna():
   tokens=re.findall(r'10\.\d{4,9}/[^\s;,]+',value.lower()) if col=='DOI' else re.findall(r'\d{4}-\d{4}-\d{4}-\d{3}[0-9X]',value.upper())
   for k in tokens:
    if k in tok:parent[find(s)]=find(tok[k])
    else:tok[k]=s
group={s:find(s) for s in parent}
d=pd.read_csv(raw,encoding_errors='replace',low_memory=False)
assert len(d)==623476
d['year']=pd.to_datetime(d.Date,errors='coerce',format='mixed').dt.year
d=d[d.Plant_rank.eq('SPECIES') & d.Pollinator_rank.eq('SPECIES') & d.Plant_unsure_id.eq('No') & d.Pollinator_unsure_id.eq('No') & pd.to_numeric(d.Interaction,errors='coerce').gt(0)].dropna(subset=['year','Latitude','Longitude'])
# Require metadata reporting all four major insect orders (FD broad-community gate).
meta['Year']=pd.to_numeric(meta.Year,errors='coerce')
elig=set(zip(meta.loc[pd.to_numeric(meta.Number_of_main_orders_recorded,errors='coerce').eq(4),'Study_id'],meta.loc[pd.to_numeric(meta.Number_of_main_orders_recorded,errors='coerce').eq(4),'Year']))
d['broad']=[(s,y) in elig for s,y in zip(d.Study_id,d.year)]
d['component']=d.Study_id.map(group)
a=pd.read_csv('B3_space_v32.csv',keep_default_na=False)
d['plant']=d.Plant_accepted_name.str.strip().str.lower()
d['visitor']=d.Pollinator_accepted_name.str.strip().str.lower()
d['family']=d.Pollinator_family.fillna('').str.strip().str.lower()
d['order']=d.Pollinator_order.fillna('').str.strip().str.lower()
d=d[d.plant.isin(a.accepted_species.str.lower())]
coords=d[['Latitude','Longitude']].drop_duplicates()
reader=shapefile.Reader('/workspace/scratch/ed42e5f44183/GSHHS_h_L1.shp')
shapes=[];info=[]
for sr in reader.iterShapeRecords():
 if sr.record['area']<20:continue
 bb=sr.shape.bbox
 if bb[2]<coords.Longitude.min() or bb[0]>coords.Longitude.max() or bb[3]<coords.Latitude.min() or bb[1]>coords.Latitude.max():continue
 shapes.append(make_valid(shape(sr.shape.__geo_interface__)));info.append((str(sr.record['id']),sr.record['area']))
tree=STRtree(shapes)
rows=[]
for lat,lon in coords.itertuples(index=False,name=None):
 ids=tree.query(Point(lon,lat),predicate='within')
 if len(ids)!=1:continue
 land,area=info[int(ids[0])]
 rows.append([lat,lon,land,'mainland' if area>7e6 else 'island'])
geo=pd.DataFrame(rows,columns=['Latitude','Longitude','land','geo'])
d=d.merge(geo,on=['Latitude','Longitude'],how='inner',validate='m:1')
print('rows',len(d),'species',d.plant.nunique(),'sites',len(geo))
print(d.groupby(['geo','broad']).agg(rows=('plant','size'),sites=('Latitude','nunique'),plants=('plant','nunique'),studies=('Study_id','nunique'),land=('land','nunique'),groups=('component','nunique')).to_string())
d[['Study_id','Network_id','year','Latitude','Longitude','land','geo','broad','component','plant','visitor','family','order','Bioregion','Sampling_method']].drop_duplicates().to_csv(root/'visits.csv',index=False)
