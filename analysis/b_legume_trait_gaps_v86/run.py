import json,sys,pandas as pd,numpy as np,pyreadr,statsmodels.api as sm
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial.distance import squareform,pdist
native,met,cov,diaz,wc,geoj,out=sys.argv[1:]
rng=np.random.default_rng(86)
D=pd.read_excel(diaz);n='Species name standardized against TPL';D=D.drop_duplicates(n).set_index(n)
T=pd.DataFrame({'h':np.log10(pd.to_numeric(D['Plant height (m)'],errors='coerce')),'s':np.log10(pd.to_numeric(D['Diaspore mass (mg)'],errors='coerce')),'w':D['Woodiness']});T=T.replace([np.inf,-np.inf],np.nan)
o=pd.read_pickle(native);o=o[o.origin_status.eq('native')]
N=o.groupby('island_id').acc.nunique()
L=o[o.acc.notna()&o.wfam.eq('Fabaceae')].drop_duplicates(['island_id','acc']).copy()
m=pd.read_csv(met).drop_duplicates('island_id').set_index('island_id')[['analysis_regime','spatial_block','area_km2']]
c=pd.read_csv(cov).drop_duplicates('island_id').set_index('island_id')[['distance_to_continent_km']+[f'climate_pc{i}' for i in range(1,5)]]
g=m.join(c,how='inner').dropna();g=g[g.analysis_regime.eq('northern_midlatitude')&g.area_km2.gt(0)].join(N.rename('N'),how='inner')
g['li']=np.log10(g.distance_to_continent_km+1);g['la']=np.log10(g.area_km2);g['ln']=np.log10(g.N)
L=L[L.island_id.isin(g.index)]
fs=[f['properties'] for f in json.load(open(geoj))['features']];U=[{k.upper():v for k,v in f.items()} for f in fs]
l2={f['LEVEL3_COD']:f['LEVEL2_COD'] for f in U};l1={f['LEVEL3_COD']:f['LEVEL1_COD'] for f in U}
R=wc.rstrip('/')+'/data/';nm=pyreadr.read_r(R+'wcvp_names.rda');nm=nm[list(nm)[0]];d=pyreadr.read_r(R+'wcvp_distributions.rda');d=d[list(d)[0]]
nm=nm[nm.taxon_rank.eq('Species')&nm.taxon_status.eq('Accepted')&nm.family.eq('Fabaceae')][['plant_name_id','taxon_name']]
for c0 in ['introduced','extinct','location_doubtful']:d=d[d[c0].astype(float).eq(0)]
nm['plant_name_id']=nm.plant_name_id.astype(float);d=d.assign(plant_name_id=d.plant_name_id.astype(float)).merge(nm,on='plant_name_id').dropna(subset=['area_code_l3'])
wt=d.groupby('taxon_name').area_code_l3.nunique()
TT=T.groupby(level=0).first();syn=L.drop_duplicates('acc').set_index('acc').accepted_species
def tr(a):
    if a in TT.index and TT.loc[a,['h','s']].notna().all():return TT.loc[a]
    b=syn.get(a)
    if b in TT.index:return TT.loc[b]
    return pd.Series({'h':np.nan,'s':np.nan,'w':None})
allsp=sorted(set(d.taxon_name.dropna())|set(L.acc));X=pd.DataFrame({a:tr(a) for a in allsp}).T
X[['h','s']]=X[['h','s']].astype(float);ok=X[['h','s']].notna().all(axis=1)
ref=X.loc[sorted(set(L.acc))];ref=ref[ref[['h','s']].notna().all(axis=1)]
Z=((X[['h','s']]-ref[['h','s']].mean())/ref[['h','s']].std())[ok]
wood=X.w.astype(str).str.lower();herb=set(X.index[wood.str.startswith('non')|wood.str.contains('herb')]);iswood=wood.eq('woody')
print('woodiness',X.w[ok].value_counts().to_dict())
def met2(P):
    q=squareform(pdist(P))+1e-9;np.fill_diagonal(q,0);return minimum_spanning_tree(q).data.max(),np.linalg.norm(P-P.mean(0),axis=1).mean()
d['l2']=d.area_code_l3.map(l2);d['l1']=d.area_code_l3.map(l1)
def pools(k,keep=None):
    r={}
    for a,b in d.groupby(k).taxon_name:
        x=[z for z in b.unique() if z in Z.index and (keep is None or z in keep)];r[a]=x
    return r
def panel(level='l2',weighted=False,mincov=.6,keep=None,B=499):
    PO=pools(level,keep);mp={'l2':l2,'l1':l1}[level];rows=[];cache={}
    for i,x in L.groupby('island_id'):
        S=[a for a in x.acc if keep is None or a in keep]
        K=[a for a in S if a in Z.index]
        if len(K)<8 or len(K)/len(S)<mincov:continue
        r=mp[x.l3.iloc[0]];po=PO.get(r,[])
        if len(po)<60 or len(K)>.9*len(po):continue
        key=(r,len(K))
        if key not in cache:
            A=Z.loc[po].to_numpy();p=wt.reindex(po).to_numpy(float) if weighted else None
            if p is not None:p=p/p.sum()
            s=np.array([met2(A[rng.choice(len(po),len(K),replace=False,p=p)]) for _ in range(B)]);cache[key]=(s.mean(0),s.std(0))
        mu,sd=cache[key];ob=np.array(met2(Z.loc[K].to_numpy()));e=(ob-mu)/sd
        rows.append([i,r,len(K),*ob,*e,iswood[K].mean(),X.h[K].median(),X.s[K].median()])
    return pd.DataFrame(rows,columns='island_id region n gap spread gap_ses spread_ses woody h s'.split()).set_index('island_id').join(g,how='inner')
V=['li','la','ln']+[f'climate_pc{i}' for i in range(1,5)]
def fit(p,y,a,name):
    p=p.dropna(subset=[y]);q=sm.add_constant((p[V]-p[V].mean())/p[V].std());cl=pd.factorize(p.spatial_block)[0]
    f=sm.OLS(p[y].astype(float),q).fit(cov_type='cluster',cov_kwds={'groups':cl});lo,hi=f.conf_int(a).loc['li']
    k=pd.qcut(p.distance_to_continent_km.rank(method='first'),4,labels=False);z=p[y].groupby(k).mean()
    return dict(panel=name,outcome=y,islands=len(p),blocks=cl.max()+1,beta=f.params.li,lower=lo,upper=hi,level=1-a,near=z[0],far=z[3],pools=p.region.nunique())
res=[];P=panel();print('islands',len(P),'median n',P.n.median())
for y in ['gap_ses','spread_ses']:res.append(fit(P,y,.025,'PRIMARY'))
for y in ['woody','h','s']:res.append(fit(P,y,.05,'descriptive'))
for nme,p in {'level-1 pool':panel('l1'),'range-weighted draws':panel(weighted=True),'coverage>=80%':panel(mincov=.8),'>50 km':P[P.distance_to_continent_km.gt(50)],'herbs only':panel(keep=herb)}.items():
    for y in ['gap_ses','spread_ses']:
        if len(p)>=60:res.append(fit(p,y,.05,nme))
        else:print(nme,'too few',len(p))
Q=pd.DataFrame(res);Q.round(4).to_csv(out,index=False);print(Q.round(3).to_string(index=False))
P['far']=P.distance_to_continent_km.gt(P.distance_to_continent_km.quantile(.75))
