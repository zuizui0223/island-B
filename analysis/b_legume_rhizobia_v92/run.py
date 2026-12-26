import re,sys,numpy as np,pandas as pd,statsmodels.api as sm
native,met,cov,s59,s62,out=sys.argv[1:]
t9,t2=open(s59).read(),open(s62).read()
NON=set(re.search(r'NON=set\("""(.*?)"""',t9,re.S).group(1).split())|set(re.search(r"NEW=OLD\|set\('(.*?)'",t2).group(1).split());UN=set(re.search(r'UNSURE=set\("(.*?)"',t9).group(1).split())|{'Pickeringia'};DR=set(re.search(r'DRIFT=set\("([^"]+)"',t9).group(1).split())
print('non-nodulating genera',len(NON),'unsure',len(UN),'drift',len(DR),'drift and non-nodulating',sorted(DR&NON))
PC=[f'climate_pc{i}' for i in range(1,5)];o=pd.read_pickle(native);N=o[o.origin_status.eq('native')].groupby('island_id').acc.nunique()
m=pd.read_csv(met).drop_duplicates('island_id').set_index('island_id')[['analysis_regime','spatial_block','area_km2']].join(pd.read_csv(cov).drop_duplicates('island_id').set_index('island_id')[['distance_to_continent_km']+PC],how='inner').dropna()
m=m[m.area_km2.gt(0)].join(N.rename('N'),how='inner');m=m[m.N>=50];m['x']=np.log10(m.distance_to_continent_km+1);m['la']=np.log10(m.area_km2);m['ln']=np.log10(m.N);V=['la','ln']+PC;RG='analysis_regime'
f=o[o.wfam.eq('Fabaceae')&o.acc.notna()&o.island_id.isin(m.index)].drop_duplicates(['island_id','acc']).copy();f['g']=f.acc.str.split().str[0];f=f[~f.g.isin(UN)];f['nod']=(~f.g.isin(NON))*1;f['dr']=f.g.isin(DR)
def tab(q):
    k=q.groupby('island_id').nod.agg(['sum','size']);k['non']=k['size']-k['sum'];return k
def X_(d):
    X=pd.concat([d[['x']],(d[V]-d[V].mean())/d[V].std()]+([pd.get_dummies(d[RG],drop_first=True,dtype=float)] if d[RG].nunique()>1 else []),axis=1);return sm.add_constant(X)
R=[]
def share(lab,q,sel=None,a=.05,mn=5):
    d=m.join(tab(q),how='inner');d=d[d['size']>=mn];d=d if sel is None else d[sel(d)];b=pd.factorize(d.spatial_block)[0]
    if len(d)<60 or b.max()+1<20:print(lab,'support fails',len(d),b.max()+1);return
    r=sm.GLM(d[['sum','non']],X_(d),family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':b});lo,hi=r.conf_int(a).loc['x'];k=pd.qcut(d.x.rank(method='first'),4,labels=False);z=100*(d['sum']/d['size']).groupby(k).mean();R.append([lab,'nodulating share, log-odds',len(d),b.max()+1,r.params.x,lo,hi,1-a,z[0],z[3]])
def count(lab,q,c,sel=None):
    d=m.join(tab(q)[c],how='left').fillna({c:0});d=d if sel is None else d[sel(d)];b=pd.factorize(d.spatial_block)[0];r=sm.OLS(np.log1p(d[c]),X_(d)).fit(cov_type='cluster',cov_kwds={'groups':b});lo,hi=r.conf_int().loc['x'];R.append([lab,'log1p number '+('nodulating' if c=='sum' else 'non-nodulating'),len(d),b.max()+1,r.params.x,lo,hi,.95,np.nan,np.nan])
def diff(lab,q1,q2,sel=None,a=.05,mn=5):
    A,B=tab(q1),tab(q2);i=A.index[A['size']>=mn].intersection(B.index[B['size']>=mn]).intersection(m.index);d=m.loc[i];d=d if sel is None else d[sel(d)]
    if len(d)<60 or d.spatial_block.nunique()<20:print(lab,'support fails',len(d),d.spatial_block.nunique());return
    Z=X_(d);X=np.vstack([np.hstack([Z,Z]),np.hstack([Z,0*Z])]);y=pd.concat([A.loc[d.index],B.loc[d.index]])[['sum','non']].to_numpy();b=pd.factorize(d.spatial_block)[0];r=sm.GLM(y,X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':np.r_[b,b]});j=Z.shape[1]+list(Z.columns).index('x');lo,hi=np.asarray(r.conf_int(a))[j];R.append([lab,'introduced minus native',len(d),b.max()+1,np.asarray(r.params)[j],lo,hi,1-a,np.nan,np.nan])
n=f[f.origin_status.eq('native')];nd=n[~n.dr];it=f[f.origin_status.eq('introduced')];big=lambda d:d.area_km2>=100
share('P1 native, no drift, >=100 km2',nd,big,.025);diff('P2 introduced minus native (no drift)',it,nd,None,.025)
share('native, no drift, all sizes',nd);share('native, no drift, <100 km2',nd,lambda d:d.area_km2<100);share('native with drift, >=100 km2',n,big);share('native, no drift, >100 km out',nd,lambda d:d.distance_to_continent_km>100);share('introduced',it);share('introduced, >=100 km2',it,big)
for z in ['northern_midlatitude','tropical']:
    s=lambda d,z=z:d[RG].eq(z);share('native, no drift, '+z,nd,s);share('introduced, '+z,it,s)
    for c in ('sum','non'):count('native, no drift, '+z,nd,c,s);count('introduced, '+z,it,c,s)
T=pd.DataFrame(R,columns='panel outcome islands blocks estimate lower upper level near_pct far_pct'.split());T.round(4).to_csv(out,index=False);print(T.round(2).to_string(index=False))
