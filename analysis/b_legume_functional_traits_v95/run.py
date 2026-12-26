import re,sys,numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
native,met,cov,diaz,s59,s62,out=sys.argv[1:];t9,t2=open(s59).read(),open(s62).read()
NON=set(re.search(r'NON=set\("""(.*?)"""',t9,re.S).group(1).split())|set(re.search(r"NEW=OLD\|set\('(.*?)'",t2).group(1).split());UN=set(re.search(r'UNSURE=set\("(.*?)"',t9).group(1).split())|{'Pickeringia'}
PC=[f'climate_pc{i}' for i in range(1,5)];V=['la','ln']+PC;o=pd.read_pickle(native);N=o[o.origin_status.eq('native')].groupby('island_id').acc.nunique();l3=o.drop_duplicates('island_id').set_index('island_id').l3
m=pd.read_csv(met).drop_duplicates('island_id').set_index('island_id')[['analysis_regime','spatial_block','area_km2']].join(pd.read_csv(cov).drop_duplicates('island_id').set_index('island_id')[['distance_to_continent_km']+PC],how='inner').dropna()
m=m[m.area_km2.gt(0)].join(N.rename('N'),how='inner');m=m[m.N>=50];m['x']=np.log10(m.distance_to_continent_km+1);m['la']=np.log10(m.area_km2);m['ln']=np.log10(m.N)
f=o[o.wfam.eq('Fabaceae')&o.acc.notna()&o.origin_status.isin(['native','introduced'])&o.island_id.isin(m.index)].drop_duplicates(['island_id','acc']).copy();f['g']=f.acc.str.split().str[0];f=f[~f.g.isin(NON|UN)]
D=pd.read_excel(diaz);k='Species name standardized against TPL';D=D[D.Family.isin(['Fabaceae','Leguminosae'])].drop_duplicates(k).set_index(k)
lg=lambda c:np.log10(pd.to_numeric(D[c],errors='coerce')).replace([np.inf,-np.inf],np.nan).dropna()
S={'height':lg('Plant height (m)'),'seed':lg('Diaspore mass (mg)'),'woody':D.Woodiness.map({'woody':1.,'non-woody':0.}).dropna(),'leafN':lg('Nmass (mg/g)'),'LMA':lg('LMA (g/m2)')}
for t,s in S.items():
    q=s.groupby(s.index.str.split().str[0].values).agg(['mean','size']);G=q[(q['size']>=2)&((q['mean']>=.9)|(q['mean']<=.1))]['mean'].round() if t=='woody' else q[q['size']>=3]['mean']
    f['s_'+t]=f.acc.map(s).fillna(f.accepted_species.map(s));f[t]=f['s_'+t].fillna(f.g.map(G))
R=[];P={}
def isl(t,mn=3):
    a=f.groupby(['island_id','origin_status'])[t].agg(['mean','count','size','sum']).unstack();ok=lambda s:(a['count'][s]>=mn)&(a['count'][s]/a['size'][s]>=.6);a=a[ok('native')&ok('introduced')]
    d=pd.DataFrame({'nat':a['mean']['native'],'int':a['mean']['introduced']});d['diff']=d.int-d.nat;d['shift']=(a['sum']['native']+a['sum']['introduced'])/(a['count']['native']+a['count']['introduced'])-d.nat
    n=f[f.origin_status.eq('native')].groupby('island_id')[t].agg(['mean','count','size']);n=n[(n['count']>=mn)&(n['count']/n['size']>=.6)]['mean'];return m.join(d,how='inner'),m.join(n.rename('nat'),how='inner')
def add(lab,t,what,d,y,slope):
    b=pd.factorize(d.spatial_block)[0]
    if len(d)<(60 if lab in('tropics','north') else 25) or (b.max()+1 if len(d) else 0)<(20 if lab in('tropics','north') else 8):print(lab,t,what,'support fails',len(d));return
    X=sm.add_constant(pd.concat([d[['x']],(d[V]-d[V].mean())/d[V].std()],axis=1)) if slope else np.ones((len(d),1));r=sm.OLS(d[y].to_numpy(float),np.asarray(X,float)).fit(cov_type='cluster',cov_kwds={'groups':b});j=1 if slope else 0;lo,hi=r.conf_int()[j]
    R.append([lab,t,what,len(d),b.max()+1,r.params[j],lo,hi,r.pvalues[j],d.nat.mean() if 'nat' in d else np.nan,d.int.mean() if 'int' in d else np.nan])
for lab,rg in (('tropics','tropical'),('north','northern_midlatitude')):
    for t in ['height','seed','woody']+(['leafN','LMA'] if lab=='north' else [])+['s_height','s_seed','s_woody']:
        a,n=isl(t);a=a[a.analysis_regime.eq(rg)];n=n[n.analysis_regime.eq(rg)]
        add(lab,t,'introduced minus native',a,'diff',0)
        if not t.startswith('s_'):add(lab,t,'shift slope',a,'shift',1);add(lab,t,'native slope',n,'nat',1);add(lab+' >1000 km',t,'introduced minus native',a[a.distance_to_continent_km>1000],'diff',0);add(lab+' >1000 km',t,'shift mean',a[a.distance_to_continent_km>1000],'shift',0)
        if lab=='tropics' and not t.startswith('s_'):
            np_=~a.spatial_block.isna()&~a.index.isin(a.index[a.distance_to_continent_km<0]);pac=PAC=None
            q=a[~l3.reindex(a.index).astype(str).isin(PACL)] if (PACL:=set(open('/dev/stdin').read().split()) if not P else P['p']) is not None else a;P['p']=PACL
            add('tropics no Pacific',t,'introduced minus native',q,'diff',0);add('tropics no Pacific',t,'shift slope',q,'shift',1)
T=pd.DataFrame(R,columns='panel trait outcome islands blocks estimate lower upper p native introduced'.split());T['holm']=np.nan
for w in ('introduced minus native','shift slope'):
    i=T.index[T.panel.eq('tropics')&T.outcome.eq(w)&T.trait.isin(['height','seed','woody'])];T.loc[i,'holm']=multipletests(T.p[i],method='holm')[1]
T.round(4).to_csv(out,index=False);print(T.round(3).to_string(index=False))
z=f[f.island_id.isin(m.index[m.analysis_regime.eq('tropical')&m.distance_to_continent_km.gt(1000)])];print(z.groupby('origin_status').g.value_counts().groupby(level=0).head(8).to_dict())
