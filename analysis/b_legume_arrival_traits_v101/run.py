import sys,numpy as np,pandas as pd
from scipy.stats import norm,t as tdist
from statsmodels.stats.multitest import multipletests
Q=pd.read_pickle(sys.argv[1]);out=sys.argv[2];m,gs,T0=Q['m'],Q['gs'],Q['T'];PC=[f'climate_pc{i}' for i in range(1,5)];rng=np.random.default_rng(101)
T0=T0.rename(columns={'hydro':'sea'});TR=['sea','seed','height','nod','uniq'];z=lambda s:(s-s.mean())/s.std()
def table(rg,which='nat',pool='P3',excl=None,sea='sea'):
    q=m[m.analysis_regime.eq(rg)];q=q if excl is None else q[q.L1.astype(str)!=excl];P=Q[which];P=P[P.island_id.isin(q.index)];c=P.g.value_counts();T=T0.copy();T['sea']=T[sea]
    keep=T.index[T[['sea','seed','height','woody','bil','nod']].notna().all(axis=1)&T.index.isin(c.index[c>=5])]
    F=T.loc[keep,['height','seed','woody','bil']].apply(z).to_numpy();pr=set(zip(P.island_id,P.g));R=[];uc={}
    for i,r in q.iterrows():
        if which=='nat':
            k=r[pool]
            if k not in uc:
                n=gs.loc[k.split('|')].max().reindex(keep).fillna(0).to_numpy();a=np.flatnonzero(n>0);D=np.sqrt(((F[a][:,None]-F[a][None])**2).sum(2));D.sort(axis=1);uc[k]=(a,n[a],D[:,1:4].mean(1))
            a,n,u=uc[k]
        else:
            k='all'
            if k not in uc:
                a=np.arange(len(keep));D=np.sqrt(((F[:,None]-F[None])**2).sum(2));D.sort(axis=1);uc[k]=(a,gs.max().reindex(keep).fillna(1).clip(lower=1).to_numpy(),D[:,1:4].mean(1))
            a,n,u=uc[k]
        R.append(pd.DataFrame({'i':i,'g':keep[a],'size':np.log(n),'uniq':u}))
    d=pd.concat(R,ignore_index=True);d['y']=[float(k in pr) for k in zip(d.i,d.g)];s=d.groupby('g').y.agg(['sum','mean']);d=d[d.g.isin(s.index[(s['sum']>=5)&(s['mean']<1)])].copy();gg=d.g.unique();Z=T.loc[gg,['sea','seed','height','nod','woody']].apply(z)
    for c_ in Z:d[c_]=d.g.map(Z[c_])
    d['uniq']=z(d.uniq);d['size']=z(d['size']);I=q[['x','la','ln']+PC];s_=I.std();s_['x']=1.;I=(I-I.mean())/s_
    for c_ in I:d[c_]=d.i.map(I[c_])
    d['b']=d.i.map(q.spatial_block);return d
def fit(d,tr,extra=(),trait_ln=False,gslope=False):
    G=pd.get_dummies(d.g,dtype=float);C=d[['x','la','ln']+PC+['size']].copy();C['size:x']=d['size']*d.x
    if 'uniq' in tr:C['uniq']=d.uniq
    for t in tr:
        C[t+':x']=d[t]*d.x;C[t+':la']=d[t]*d.la;C[t+':c1']=d[t]*d.climate_pc1
        if trait_ln:C[t+':ln']=d[t]*d.ln
    if gslope:
        for g in G:C['S_'+g]=G[g]*d.x
        C=C.drop(columns=['x','size:x'])
    X=np.column_stack([C.to_numpy(),G.to_numpy()]);y=d.y.to_numpy();lam=np.r_[np.full(C.shape[1],1e-6),np.full(G.shape[1],1e-3)]
    if gslope:lam[[k for k,c in enumerate(C) if c.startswith('S_')]]=.5
    b=np.zeros(X.shape[1])
    for _ in range(60):
        p=1/(1+np.exp(-np.clip(X@b,-30,30)));H=(X*(p*(1-p))[:,None]).T@X+np.diag(lam);s=np.linalg.solve(H,X.T@(y-p)-lam*b);b+=s
        if abs(s).max()<1e-7:break
    p=1/(1+np.exp(-np.clip(X@b,-30,30)));Hi=np.linalg.inv((X*(p*(1-p))[:,None]).T@X+np.diag(lam))
    if gslope:return {c[2:]:(b[k],Hi[k,k]) for k,c in enumerate(C) if c.startswith('S_')}
    U=X*(y-p)[:,None]
    def meat(k):
        c=pd.factorize(k)[0];M=np.zeros((c.max()+1,X.shape[1]));np.add.at(M,c,U);return M.T@M*(len(M)/(len(M)-1))
    V=Hi@(meat(d.g)+meat(d.b)-meat(d.g.astype(str)+'|'+d.b.astype(str)))@Hi;Vg=Hi@meat(d.g)@Hi;se=np.sqrt(np.maximum(np.diag(V),np.diag(Vg)));dof=min(d.g.nunique(),d.b.nunique())-1
    return {c:(b[k],se[k],2*tdist.sf(abs(b[k]/se[k]),dof),dof) for k,c in enumerate(C)}
O=[]
def rec(lab,d,tr,mode,**k):
    F_=fit(d,tr,**k)
    for t in tr:
        b,s,p,df=F_[t+':x'];q=tdist.ppf(.975,df);O.append([lab,mode,t,d.i.nunique(),d.g.nunique(),b,b-q*s,b+q*s,p,2.8*s])
def run(lab,d,joint=True,**k):
    for t in TR:rec(lab,d,[t],'single',**k)
    if joint:rec(lab,d,TR,'joint',**k)
def perm(lab,d):
    S=fit(d,[],gslope=True);g=list(S);b=np.array([S[k][0] for k in g]);v=np.array([S[k][1] for k in g]);q=d.drop_duplicates('g').set_index('g').loc[g].copy();q['uniq']=d.groupby('g').uniq.mean();q['size']=d.groupby('g')['size'].mean();w=np.sqrt(1/(v+max(.01,b.var()-v.mean())))
    for t in TR:
        def co(x):return np.linalg.lstsq(np.column_stack([np.ones(len(b)),x,q['size']])*w[:,None],b*w,rcond=None)[0][1]
        x=q[t].to_numpy();c=co(x);n=np.array([co(rng.permutation(x)) for _ in range(1999)]);O.append([lab,'two-step, permutation',t,d.i.nunique(),len(g),c,np.nan,np.nan,(1+(abs(n)>=abs(c)).sum())/2000,np.nan])
    return pd.Series(b,index=g).sort_values()
Td=table('tropical');print('tropics rows',len(Td),'genera',Td.g.nunique(),'presence',Td.y.mean().round(3));run('TROPICS',Td);gb=perm('TROPICS',Td)
Nd=table('northern_midlatitude');print('north rows',len(Nd),'genera',Nd.g.nunique());run('NORTH',Nd);perm('NORTH',Nd)
rec('tropics, sea and seed only',Td,['sea','seed'],'joint');rec('tropics, woody',Td,['woody'],'single')
for lab,d in [('tropics, drift list',table('tropical',sea='drift')),('tropics, nearest pool',table('tropical',pool='P1')),('tropics, no Pacific',table('tropical',excl='6')),('tropics, introduced',table('tropical','intr')),('north, introduced',table('northern_midlatitude','intr'))]:run(lab,d)
run('tropics, trait x richness',Td,joint=False,trait_ln=True)
R=pd.DataFrame(O,columns='panel model trait islands genera estimate lower upper p mde80'.split());R['holm']=np.nan
for l in('TROPICS','NORTH'):
    i=R.index[R.panel.eq(l)&R.model.eq('single')];R.loc[i,'holm']=multipletests(R.p[i],method='holm')[1]
R.round(4).to_csv(out,index=False);pd.set_option('display.width',200);print(R.round(3).to_string(index=False))
print('slowest to drop out',gb.tail(12).round(2).to_dict());print('fastest',gb.head(12).round(2).to_dict())
# plain picture: share of source-pool genera present, by trait half and distance band
Td['band']=pd.cut(Td.i.map(m.distance_to_continent_km),[-1,30,300,1000,1e5],labels=['0-30','30-300','300-1000','>1000'])
for t in['sea','seed','height','nod','uniq']:
    h=np.where(Td[t]>Td.drop_duplicates('g')[t].quantile(.75 if t=='sea' else .5) if t!='nod' else Td.nod>0,'high','low');print(t,(100*Td.groupby([h,'band'],observed=True).y.mean().unstack()).round(1).to_dict('index'))
