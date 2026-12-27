import sys,json,numpy as np,pandas as pd,pyreadr,warnings;warnings.filterwarnings('ignore')
from shapely.geometry import shape
from shapely.ops import unary_union,nearest_points
OUT=sys.argv[4];F=json.load(open(sys.argv[1]))['features'];U=[{a.upper():b for a,b in f['properties'].items()} for f in F];G=[shape(f['geometry']).buffer(0) for f in F]
big=[q for q in unary_union([q.buffer(.02) for q in G]).geoms if q.area>400];con=[i for i,q in enumerate(G) if U[i]['LEVEL3_COD'] not in('ANT','GNL') and sum(q.intersection(b).area for b in big)>.5*q.area];C=[G[i].simplify(.05) for i in con]
def hav(a,b,c,d):
    a,b,c,d=map(np.radians,(a,b,c,d));return 12742*np.arcsin(np.sqrt(np.sin((c-a)/2)**2+np.cos(a)*np.cos(c)*np.sin((d-b)/2)**2))
from shapely.affinity import translate
from shapely.ops import transform
ar=[transform(lambda x,y,z=None:(np.radians(x)*6371,6371*np.sin(np.radians(y))),q).area for q in G];R=[]
for i,q in enumerate(G):
    if i in con or U[i]['LEVEL3_COD']=='ANT':continue
    b=1e9;w={}
    for dx in(-360,0,360):
        s=translate(q,dx)
        for _,k in sorted((c.distance(s),k) for k,c in enumerate(C))[:14]:
            x,y=nearest_points(C[k],s);h=hav(y.y,y.x,x.y,x.x)
            b=min(b,h);z=str(U[con[k]]['LEVEL2_COD']);w[z]=min(h,w.get(z,1e9))
    c=q.centroid;R.append([U[i]['LEVEL3_COD'],U[i]['LEVEL3_NAM'],str(U[i]['LEVEL1_COD']),b,ar[i],c.y,c.x,'|'.join(sorted(w,key=w.get)[:3])])
A=pd.DataFrame(R,columns='l3 name l1 km area lat lon src'.split()).set_index('l3');
P=sys.argv[2].rstrip('/')+'/data/';n=pyreadr.read_r(P+'wcvp_names.rda');n=n[list(n)[0]];d=pyreadr.read_r(P+'wcvp_distributions.rda');d=d[list(d)[0]]
n=n[n.taxon_rank.eq('Species')&n.taxon_status.eq('Accepted')][['plant_name_id','genus','family','taxon_name','lifeform_description']];n['plant_name_id']=n.plant_name_id.astype(float)
for c in['introduced','extinct','location_doubtful']:d=d[d[c].astype(float).eq(0)]
d=d.assign(plant_name_id=d.plant_name_id.astype(float)).merge(n,on='plant_name_id').dropna(subset=['area_code_l3']).drop_duplicates(['plant_name_id','area_code_l3']);d['nr']=d.groupby('plant_name_id').area_code_l3.transform('size')
j=pd.read_csv(sys.argv[3],low_memory=False);s=j.groupby('Accepted_Name').Seed_Dispersal_Category.agg(lambda x:x.iloc[0] if x.nunique()==1 else None).dropna();g=s.groupby(s.index.str.split().str[0]).agg(lambda x:x.value_counts().index[0] if x.value_counts(normalize=True).iloc[0]>=.7 else None).dropna();d['mode']=d.genus.map(g)
d['l2']=d.area_code_l3.map({u['LEVEL3_COD']:str(u['LEVEL2_COD']) for u in U});d['cont']=d.area_code_l3.isin([U[k]['LEVEL3_COD'] for k in con]);d.to_pickle(OUT+'_wd.pkl');A.to_pickle(OUT+'_arch.pkl');print('regions',len(A),'rows',len(d))
