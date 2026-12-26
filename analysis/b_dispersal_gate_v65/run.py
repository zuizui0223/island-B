"""v65: see PROTOCOL.md. --pools is the pickle written by v63 prepare.py (range sizes only)."""
import argparse,pickle
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
ap=argparse.ArgumentParser()
for x in ['native','geography','islands','dispersal','pools','output']:ap.add_argument('--'+x,type=Path,required=True)
A=ap.parse_args();PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4'];BASE=['li','la','ln']+PCS
rng=pickle.load(open(A.pools,'rb'))['rng']
o=pd.read_pickle(A.native);o=o[o.origin_status.eq('native')&o.acc.notna()].drop_duplicates(['island_id','acc']).copy();N=o.groupby('island_id').size()
m=pd.read_csv(A.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
c=pd.read_csv(A.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id')
g=m.join(c,how='inner').dropna().join(N.rename('N'));g=g[g.area_km2.gt(0)&g.analysis_regime.eq('tropical')&(g.N>=50)]
g['li']=np.log10(g.distance_to_continent_km+1);g['la']=np.log10(g.area_km2);g['ln']=np.log10(g.N)
o=o[o.island_id.isin(g.index)]
j=pd.read_csv(A.dispersal,low_memory=False);j=j.groupby('Accepted_Name').Seed_Dispersal_Category.agg(lambda x:x.iloc[0] if x.nunique()==1 else None).dropna()
o['mode']=o.acc.map(j);o['r']=o.acc.map(rng);o['leg']=o.wfam.eq('Fabaceae');rows=[]
def fit(name,grp,d,y,extra=(),kind='logit'):
    v=BASE+list(extra);X=sm.add_constant((d[v]-d[v].mean())/d[v].std(ddof=0));k=pd.factorize(d.spatial_block)[0]
    M=sm.GLM(d[y],X,family=sm.families.Binomial()) if kind=='logit' else sm.OLS(100*d[y],X)
    r=M.fit(cov_type='cluster',cov_kwds={'groups':k});lo,hi=r.conf_int().loc['li'];q=pd.qcut(d.li.rank(method='first'),4,labels=False);z=100*d[y].groupby(q).mean()
    rows.append([grp,name,len(d),k.max()+1,'log-odds' if kind=='logit' else 'points',r.params.li,lo,hi,z[0],z[3]])
def group(grp,x,mins=10):
    s=x[x['mode'].notna()].copy();s['h']=s['mode'].eq('Hydrochory').astype(float);k=s.groupby('island_id').h.agg(['sum','size','mean']);T=x.groupby('island_id').size()
    sp=s.drop_duplicates('acc').copy();sp['c']=pd.qcut(sp.r.rank(method='first'),10,labels=False);e=sp.groupby('c').h.mean();s['e']=s.acc.map(sp.set_index('acc').c).map(e)
    d=g.join(k,how='inner').join(T.rename('T')).join(s.groupby('island_id').e.mean());d=d[d['size']>=mins];d['cov']=d['size']/d['T'];d['all']=d['sum']/d['T'];d['res']=d['mean']-d.e
    fit('unadjusted',grp,d,'mean')
    half=d.li.gt(d.li.median());lo=max(d['cov'][half].quantile(.1),d['cov'][~half].quantile(.1));hi=min(d['cov'][half].quantile(.9),d['cov'][~half].quantile(.9))
    fit('G1 coverage',grp,d[d['cov'].between(lo,hi)],'mean',['cov']);fit('G2 unknowns not sea-dispersed',grp,d,'all');fit('G3 beyond range size',grp,d,'res',kind='ols')
    b=d[d.area_km2>=100];fit('islands of 100 km2 or more',grp,b,'mean')
    if grp=='all families':
        fit('G3 on islands of 100 km2 or more',grp,b,'res',kind='ols')
        for md in ['Zoochory','Anemochory','Autochory']:
            d[md]=s['mode'].eq(md).groupby(s.island_id).mean().reindex(d.index);fit(md,grp,d,md)
        q=pd.qcut(d.li.rank(method='first'),4,labels=False);print('coverage by isolation quarter',(100*d['cov'].groupby(q).mean()).round(1).tolist(),'median km',d.distance_to_continent_km.groupby(q).median().round().tolist())
        print('hydro share by range class %',(100*e).round(1).tolist());far=d.index[q==3];w=s[s.island_id.isin(far)&s.h.eq(1)];print('hydro spp',int(sp.h.sum()),'of',len(sp),'| far-quarter top:',w.acc.value_counts().head(14).to_dict())
group('all families',o);group('other families',o[~o.leg]);group('legumes',o[o.leg],5)
R=pd.DataFrame(rows,columns='group test islands blocks unit estimate lower upper nearest_pct farthest_pct'.split());R.round(4).to_csv(A.output,index=False);print(R.round(2).to_string(index=False))
