"""Assign regional native status from public WCVP. Needs clones of matildabrown/rWCVPdata (c0c0be70) and tdwg/wgsrpd (52da7828)."""
import argparse,pyreadr,pandas as pd,numpy as np,json
from shapely.geometry import shape,Point
from shapely import STRtree
p=argparse.ArgumentParser()
for x in ['wcvp','wgsrpd','occurrence','islands','pickle','status']:p.add_argument('--'+x,required=True)
A_=p.parse_args();R=A_.wcvp.rstrip('/')+'/data/'
n=pyreadr.read_r(R+'wcvp_names.rda');n=n[list(n)[0]];print(n.columns.tolist())
d=pyreadr.read_r(R+'wcvp_distributions.rda');d=d[list(d)[0]];print(d.columns.tolist(),len(d))
n=n[n.taxon_rank.eq('Species')]
n=n[n.accepted_plant_name_id.notna()];acc=n[n.taxon_status.eq('Accepted')]
A=acc.drop_duplicates('taxon_name',keep=False).set_index('taxon_name').accepted_plant_name_id
s=n[~n.taxon_name.isin(acc.taxon_name)&n.taxon_status.isin(['Synonym','Orthographic','Unplaced'])];S=s.groupby('taxon_name').accepted_plant_name_id.agg(['nunique','first']);S=S[S['nunique'].eq(1)]['first']
fam=n.drop_duplicates('accepted_plant_name_id').set_index('accepted_plant_name_id').family
accname=acc.set_index('plant_name_id').taxon_name
o=pd.read_csv(A_.occurrence,usecols=['island_id','species']).drop_duplicates()
o['pid']=o.species.map(A).fillna(o.species.map(S));print('name match species',o.drop_duplicates('species').pid.notna().mean(),'records',o.pid.notna().mean())
m=pd.read_csv(A_.islands,usecols=['island_id','island_latitude','island_longitude']).drop_duplicates('island_id')
fs=json.load(open(A_.wgsrpd.rstrip('/')+'/geojson/level3.geojson'))['features'];G=[shape(f['geometry']).buffer(0) for f in fs];C=[f['properties'].get('LEVEL3_COD') or f['properties'].get('LEVEL3_COD'.lower()) for f in fs]
t=STRtree(G);pts=[Point(x,y) for x,y in zip(m.island_longitude,m.island_latitude)];ix=[t.nearest(p) for p in pts];m['l3']=[C[i] for i in ix];m['deg']=[G[i].distance(p) for i,p in zip(ix,pts)];print('nearest deg quantiles',m.deg.quantile([.5,.9,.95,.99,1]).round(2).tolist())
m=m[m.deg<=1]
d=d[d.extinct.astype(float).eq(0)&d.location_doubtful.astype(float).eq(0)].dropna(subset=['area_code_l3']);d['plant_name_id']=d.plant_name_id.astype(o.pid.dropna().dtype)
k=d.groupby(['plant_name_id','area_code_l3']).introduced.agg(lambda x:float(x.astype(float).max())).rename('intro').reset_index()
o=o.merge(m[['island_id','l3']],on='island_id').merge(k,left_on=['pid','l3'],right_on=['plant_name_id','area_code_l3'],how='left')
o['origin_status']=np.where(o.intro.eq(0),'native',np.where(o.intro.eq(1),'introduced','unresolved'));o['wfam']=o.pid.map(fam);o['acc']=o.pid.map(accname)
print(o.origin_status.value_counts(normalize=True));f=o[o.wfam.eq('Fabaceae')];print('legume',f.origin_status.value_counts(normalize=True).round(3).to_dict())
o=o.rename(columns={'species':'accepted_species'});o.to_pickle(A_.pickle);o[['island_id','accepted_species','origin_status']].to_csv(A_.status,index=False)
