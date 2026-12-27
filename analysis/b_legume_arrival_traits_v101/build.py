"""Build the genus x island table. No distance effect is computed here."""
import json,re,sys,numpy as np,pandas as pd,pyreadr
from shapely.geometry import shape,Point
from shapely.ops import unary_union,nearest_points
native,met,cov,diaz,wc,geoj,wang,jin,s59,s62,out=sys.argv[1:]
PC=[f'climate_pc{i}' for i in range(1,5)]
o=pd.read_pickle(native);N=o[o.origin_status.eq('native')].groupby('island_id').acc.nunique();l3i=o.drop_duplicates('island_id').set_index('island_id').l3
m=pd.read_csv(met).drop_duplicates('island_id').set_index('island_id')[['analysis_regime','spatial_block','area_km2','island_latitude','island_longitude']]
m=m.join(pd.read_csv(cov).drop_duplicates('island_id').set_index('island_id')[['distance_to_continent_km']+PC],how='inner').dropna();m=m[m.area_km2.gt(0)].join(N.rename('N'),how='inner');m=m[m.N>=50]
m['x']=np.log10(m.distance_to_continent_km+1);m['la']=np.log10(m.area_km2);m['ln']=np.log10(m.N)
ge=json.load(open(geoj))['features'];U=[{a.upper():b for a,b in f['properties'].items()} for f in ge];l2={u['LEVEL3_COD']:str(u['LEVEL2_COD']) for u in U};l1={u['LEVEL3_COD']:str(u['LEVEL1_COD']) for u in U}
G=[shape(f['geometry']).buffer(0) for f in ge];big=[q for q in unary_union([q.buffer(.02) for q in G]).geoms if q.area>400]
con=[i for i,q in enumerate(G) if U[i]['LEVEL3_COD'] not in('ANT','GNL') and sum(q.intersection(b).area for b in big)>.5*q.area];CG=[G[i].simplify(.02) for i in con]
def hav(a,b,c,d):
    a,b,c,d=map(np.radians,(a,b,c,d));return 12742*np.arcsin(np.sqrt(np.sin((c-a)/2)**2+np.cos(a)*np.cos(c)*np.sin((d-b)/2)**2))
def near(la,lo):
    r={}
    for dx in(-360,0,360):
        p=Point(lo+dx,la)
        for _,i in sorted((q.distance(p),i) for i,q in enumerate(CG))[:14]:
            z=nearest_points(CG[i],p)[0];k=hav(la,lo,z.y,z.x);c=l2[U[con[i]]['LEVEL3_COD']];r[c]=min(k,r.get(c,1e9))
    return sorted(r,key=r.get)[:3]
nr=[near(a,b) for a,b in zip(m.island_latitude,m.island_longitude)];m['P1']=[z[0] for z in nr];m['P3']=['|'.join(z) for z in nr];m['L1']=l3i.reindex(m.index).map(l1)
R=wc.rstrip('/')+'/data/';nm=pyreadr.read_r(R+'wcvp_names.rda');nm=nm[list(nm)[0]];d=pyreadr.read_r(R+'wcvp_distributions.rda');d=d[list(d)[0]]
nm=nm[nm.taxon_rank.eq('Species')&nm.taxon_status.eq('Accepted')&nm.family.eq('Fabaceae')][['plant_name_id','taxon_name']].dropna()
for c in['introduced','extinct','location_doubtful']:d=d[d[c].astype(float).eq(0)]
nm['plant_name_id']=nm.plant_name_id.astype(float);d=d.assign(plant_name_id=d.plant_name_id.astype(float)).merge(nm,on='plant_name_id').dropna(subset=['area_code_l3']);d['g']=d.taxon_name.str.split().str[0];d['l2']=d.area_code_l3.map(l2)
gs=d.groupby(['l2','g']).taxon_name.nunique().unstack(fill_value=0)
f=o[o.wfam.eq('Fabaceae')&o.acc.notna()&o.island_id.isin(m.index)].drop_duplicates(['island_id','acc']).copy();f['g']=f.acc.str.split().str[0]
# genus traits
D=pd.read_excel(diaz);k='Species name standardized against TPL';D=D[D.Family.isin(['Fabaceae','Leguminosae'])].drop_duplicates(k).set_index(k)
lg=lambda c:np.log10(pd.to_numeric(D[c],errors='coerce')).replace([np.inf,-np.inf],np.nan).dropna();g0=lambda s:s.groupby(s.index.str.split().str[0].values)
T=pd.DataFrame(index=sorted(set(d.g)|set(f.g)))
for n,s in {'height':lg('Plant height (m)'),'seed':lg('Diaspore mass (mg)'),'woody':D.Woodiness.map({'woody':1.,'non-woody':0.}).dropna()}.items():T[n]=g0(s).mean();T['n_'+n]=g0(s).size()
w=pd.read_csv(wang,low_memory=False).drop_duplicates('accepted_species').set_index('accepted_species');w=w[w.family.eq('Fabaceae')].raw_symmetry.map({'BiSymmetry':1.,'RadSymmetry':0.}).dropna();T['bil']=g0(w).mean()
j=pd.read_csv(jin,low_memory=False);j=j.groupby('Accepted_Name').Seed_Dispersal_Category.agg(lambda x:x.iloc[0] if x.nunique()==1 else None).dropna();j=j[j.index.str.split().str[0].isin(T.index)]
T['hydro']=g0(j.eq('Hydrochory')*1.).mean();T['n_disp']=g0(j).size()
t9,t2=open(s59).read(),open(s62).read();NON=set(re.search(r'NON=set\("""(.*?)"""',t9,re.S).group(1).split())|set(re.search(r"NEW=OLD\|set\('(.*?)'",t2).group(1).split());UN=set(re.search(r'UNSURE=set\("(.*?)"',t9).group(1).split())|{'Pickeringia'};DR=set(re.search(r'DRIFT=set\("([^"]+)"',t9).group(1).split())
T['nod']=[np.nan if g in UN else float(g not in NON) for g in T.index];T['drift']=[float(g in DR) for g in T.index]
pd.to_pickle(dict(m=m,gs=gs,T=T,nat=f[f.origin_status.eq('native')][['island_id','g']].drop_duplicates(),intr=f[f.origin_status.eq('introduced')][['island_id','g']].drop_duplicates()),out)
Q=pd.read_pickle(out);na=Q['nat'].groupby('island_id').g.agg(set)
for rg in['tropical','northern_midlatitude']:
    q=m[m.analysis_regime.eq(rg)];pool1={i:set(gs.columns[gs.loc[p]>0]) for i,p in q.P1.items()};pool3={i:set(gs.columns[(gs.loc[p.split('|')]>0).any()]) for i,p in q.P3.items()}
    tot=sum(len(na.get(i,set())) for i in q.index);print(rg,'islands',len(q),'no native legume',sum(i not in na.index for i in q.index),'native genus records',tot,'inside nearest pool %.2f, 3-region pool %.2f'%(sum(len(na.get(i,set())&pool1[i]) for i in q.index)/tot,sum(len(na.get(i,set())&pool3[i]) for i in q.index)/tot),'mean pool',np.mean([len(v) for v in pool1.values()]).round(),np.mean([len(v) for v in pool3.values()]).round())
    c=Q['nat'][Q['nat'].island_id.isin(q.index)].g.value_counts();g5=c.index[c>=5];z=T.loc[g5];print('  genera on >=5 islands',len(g5),'with trait',{a:int(z[a].notna().sum()) for a in['height','seed','woody','bil','hydro','nod']},'complete height+seed+nod',int(z[['height','seed','nod']].notna().all(axis=1).sum()),'+hydro',int(z[['height','seed','nod','hydro']].notna().all(axis=1).sum()),'non-nod',int((z.nod==0).sum()),'drift',int(z.drift.sum()),'hydro>=.5',int((z.hydro>=.5).sum()))
z=T.dropna(subset=['hydro']);print('drift list against Jin share',z.groupby('drift').hydro.agg(['mean','size']).round(2).to_dict('index'));print('correlations',T[['height','seed','woody','hydro','drift','nod']].corr().round(2).to_string())
