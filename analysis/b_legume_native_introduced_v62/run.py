"""v62 (see PROTOCOL.md) and an audit of the v59 nodulation contrast."""
import argparse,re
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
ap=argparse.ArgumentParser()
for x in ['native','geography','islands','dispersal','v59-source','output-dir']:ap.add_argument('--'+x,type=Path,required=True)
A=ap.parse_args();PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4'];src=A.v59_source.read_text()
OLD=set(re.search(r'NON=set\("""(.*?)"""',src,re.S).group(1).split());UN=set(re.search(r'UNSURE=set\("(.*?)"',src).group(1).split())|{'Pickeringia'}
NEW=OLD|set('Castanospermum Alexa Xanthocercis Cordyla Dermatophyllum Tetrapleura Xylia Amherstia Acrocarpus'.split())
o=pd.read_pickle(A.native).drop_duplicates(['island_id','acc']);nat=o[o.origin_status.eq('native')];N=nat.groupby('island_id').acc.nunique()
m=pd.read_csv(A.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
c=pd.read_csv(A.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id')
geo=m.join(c,how='inner').dropna().join(N.rename('N'));geo=geo[geo.area_km2.gt(0)&geo.analysis_regime.eq('tropical')&(geo.N>=50)]
geo['li']=np.log10(geo.distance_to_continent_km+1);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N);VV=['li','la','ln']+PCS
L=o[o.wfam.eq('Fabaceae')&o.island_id.isin(geo.index)&o.origin_status.isin(['native','introduced'])].copy();L['g']=L.acc.str.split().str[0]
j=pd.read_csv(A.dispersal,low_memory=False);j=j.groupby('Accepted_Name').Seed_Dispersal_Category.agg(lambda x:x.iloc[0] if x.nunique()==1 else None).dropna()
d=L.acc.map(j);L['hydro']=d.eq('Hydrochory').where(d.notna()).astype(float)
cl=lambda S:L.g.isin(S).where(~L.g.isin(UN)).astype(float)
L['non']=cl(NEW);L['non_old']=cl(OLD)
def glm(y,X,g):return sm.GLM(y,X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(g)[0]})
rows=[]
def contrast(name,y,k,x=None):
    x=(L if x is None else x).dropna(subset=[y]);t=x.groupby(['island_id','origin_status'])[y].agg(['mean','size']).unstack()
    t=t[(t['size'].reindex(columns=['native','introduced'])>=k).all(axis=1)];z=geo.loc[t.index];Z=(z[VV]-z[VV].mean())/z[VV].std(ddof=0)
    q=pd.qcut(z.distance_to_continent_km.rank(method='first'),4,labels=False)
    P=[]
    for s,e in [('native',1.),('introduced',0.)]:
        a=Z.copy();a.insert(0,'const',1.);b=(a*e).add_prefix('n_');P.append(pd.concat([a,b],axis=1).assign(y=t['mean'][s],g=z.spatial_block))
    P=pd.concat(P,ignore_index=True);X=P.drop(columns=['y','g']);r=glm(P.y,X,P.g);ci=r.conf_int(.025)
    C=np.zeros(X.shape[1]);C[X.columns.get_loc('li')]=C[X.columns.get_loc('n_li')]=1;w=r.t_test(C);wl=w.conf_int(.025)[0]
    f=lambda s:t['mean'][s].groupby(q).mean().mul(100).to_numpy()
    for lab,v,lo,hi,near,far in [('native slope',w.effect[0],*wl,f('native')[0],f('native')[3]),('introduced slope',r.params.li,*ci.loc['li'],f('introduced')[0],f('introduced')[3]),('native minus introduced',r.params.n_li,*ci.loc['n_li'],np.nan,np.nan)]:
        rows.append([name,lab,len(z),z.spatial_block.nunique(),v,lo,hi,near,far])
contrast('A hydrochorous share (5+5)','hydro',5);contrast('B non-nodulating share (5+5)','non',5)
contrast('sens A 3+3','hydro',3);contrast('sens B 3+3','non',3);contrast('sens B Senna removed 5+5','non',5,L[L.g.ne('Senna')])
R=pd.DataFrame(rows,columns='contrast term islands blocks log_odds lower975 upper975 nearest_pct farthest_pct'.split());R.round(4).to_csv(A.output_dir/'NATIVE_INTRODUCED.csv',index=False);print(R.round(2).to_string(index=False))
# audit of v59 primary
au=[];Nl=L[L.origin_status.eq('native')]
def prim(name,y='non',x=Nl,weight=False,keep=True):
    k=x.dropna(subset=[y]).groupby('island_id')[y].agg(['mean','size']);k=k[k['size']>=5];z=geo.loc[k.index];X=sm.add_constant((z[VV]-z[VV].mean())/z[VV].std(ddof=0))
    r=sm.GLM(k['mean'],X,family=sm.families.Binomial(),freq_weights=k['size'] if weight else None).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(z.spatial_block)[0]});lo,hi=r.conf_int().loc['li']
    if keep:au.append([name,len(k),z.spatial_block.nunique(),r.params.li,lo,hi])
    return r.params.li
prim('v59 primary as published','non_old');prim('corrected genus list');prim('corrected, legume-count weights',weight=True)
prim('corrected, islands beyond 100 km',x=Nl[Nl.island_id.isin(geo.index[geo.distance_to_continent_km>100])])
bl=geo.spatial_block;B=[prim('',x=Nl[Nl.island_id.map(bl).ne(b)],keep=False) for b in bl.unique()]
G=Nl[Nl.non.eq(1)].g.value_counts().index[:25];E={g:prim('',x=Nl[Nl.g.ne(g)],keep=False) for g in G}
U=pd.DataFrame(au,columns='check islands blocks log_odds lower95 upper95'.split());U.round(4).to_csv(A.output_dir/'V59_AUDIT.csv',index=False);print(U.round(3).to_string(index=False))
print('leave one block out',round(min(B),3),round(max(B),3));e=pd.Series(E).sort_values();print('leave one non-nodulating genus out',e.round(3).iloc[[0,1,-2,-1]].to_dict())
print(L.groupby('origin_status').agg(species=('acc','nunique'),scored_h=('hydro','count')));print('introduced top',L[L.origin_status.eq('introduced')].g.value_counts().head(8).to_dict())
