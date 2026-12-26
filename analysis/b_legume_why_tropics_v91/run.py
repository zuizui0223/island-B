import sys,re,numpy as np,pandas as pd
from pathlib import Path
# reuse the committed v86 loader (everything before its first panel run)
src=(Path(__file__).resolve().parents[1]/'b_legume_trait_gaps_v86'/'run.py').read_text().split('res=[];P=panel()')[0]
exec(src.replace('sys.argv[1:]','sys.argv[1:8]'))
rng=np.random.default_rng(87);PC=[f'climate_pc{i}' for i in range(1,5)]
def setup(d,y,fe,ctrl):
    d=d.dropna(subset=[y]).copy();c=d[ctrl];X=np.column_stack([np.ones(len(d)),d.x,(c-c.mean())/c.std()]+([pd.get_dummies(d[fe],drop_first=True).to_numpy(float)] if fe and d[fe].nunique()>1 else []))
    return d,X,d[y].to_numpy(float),pd.factorize(d.spatial_block)[0]
def cands(x,cl):
    out=[]
    for t in np.unique(np.quantile(x,np.linspace(.1,.9,30))):
        s=x>t
        if len(np.unique(cl[s]))>=10 and len(np.unique(cl[~s]))>=10:out+= [('step',t,s.astype(float)),('slope',t,np.maximum(0,x-t))]
    return out
def tstats(X,Y,cl,cs):
    Q,_=np.linalg.qr(X);R=Y-Q@(Q.T@Y);G=np.zeros((cl.max()+1,len(cl)));G[cl,np.arange(len(cl))]=1;T=[];B=[]
    for _,_,z in cs:
        r=z-Q@(Q.T@z);s=r@r
        if s<1e-8:T.append(np.zeros(Y.shape[1]));B.append(T[-1]);continue
        b=r@R/s;E=R-np.outer(r,b);v=((G@(r[:,None]*E))**2).sum(0)/s**2;T.append(b*b/v);B.append(b)
    return np.array(T),np.array(B)
def lin(X,y,cl):
    P=np.linalg.pinv(X.T@X);b=P@X.T@y;e=y-X@b;S=pd.DataFrame(X*e[:,None]).groupby(cl).sum().to_numpy();k=len(S);se=np.sqrt((P@S.T@S@P)[1,1]*k/(k-1));return b[1],b[1]-1.96*se,b[1]+1.96*se
def test(name,d,y,fe,ctrl=['la','ln']+PC,B=1999,loc=False):
    d,X,yy,cl=setup(d,y,fe,ctrl);x=d.x.to_numpy();cs=cands(x,cl)
    if not cs or cl.max()+1<20:print(name,'support fails');return
    T,b=tstats(X,yy[:,None],cl,cs);k=T[:,0].argmax();Q,_=np.linalg.qr(X);f=Q@(Q.T@yy);e=yy-f
    W=rng.choice([-1.,1.],(cl.max()+1,B))[cl];Ts,_=tstats(X,f[:,None]+e[:,None]*W,cl,cs);p=(1+(Ts.max(0)>=T[k,0]).sum())/(1+B)
    l=lin(X,yy,cl);r=dict(test=name,islands=len(d),blocks=cl.max()+1,mean=yy.mean(),linear=l[0],lo=l[1],hi=l[2],best=cs[k][0],km=10**cs[k][1]-1,effect=b[k,0],P=p)
    if loc:
        g=[np.flatnonzero(cl==i) for i in range(cl.max()+1)];tt=[]
        for _ in range(500):
            pick=rng.integers(0,len(g),len(g));ii=np.concatenate([g[a] for a in pick]);c2=np.concatenate([np.full(len(g[a]),q) for q,a in enumerate(pick)])
            z=[(a,t,v[ii]) for a,t,v in cs];q,_=tstats(X[ii][:,X[ii].std(0)+(np.arange(X.shape[1])==0)>0],yy[ii][:,None],c2,z);tt.append(10**z[q[:,0].argmax()][1]-1)
        r['km_lo'],r['km_hi']=np.percentile(tt,[5,95])
    print(name,'done',round(p,4),flush=True);RES.append(r)

RES=[]
from scipy.cluster.hierarchy import linkage
F=D[D.Family.isin(['Fabaceae','Leguminosae'])];w=pd.read_csv(sys.argv[8],low_memory=False).drop_duplicates('accepted_species').set_index('accepted_species');w=w[w.family.eq('Fabaceae')].raw_symmetry.dropna()
SR={'h':np.log10(pd.to_numeric(F['Plant height (m)'],errors='coerce')).replace([np.inf,-np.inf],np.nan).dropna(),'s':np.log10(pd.to_numeric(F['Diaspore mass (mg)'],errors='coerce')).replace([np.inf,-np.inf],np.nan).dropna(),'wood':F.Woodiness.map({'woody':1.,'non-woody':0.}).dropna(),'sym':w.map({'BiSymmetry':1.,'RadSymmetry':0.}).dropna()}
A0=o[o.acc.notna()&o.wfam.eq('Fabaceae')].drop_duplicates(['island_id','acc']);sy=A0.drop_duplicates('acc').set_index('acc').accepted_species
names=pd.Index(sorted(set(d.taxon_name.dropna())|set(A0.acc)));gen=names.str.split().str[0];TS=pd.DataFrame(index=names);TG=pd.DataFrame(index=names)
for k,s in SR.items():
    gg=s.groupby(s.index.str.split().str[0].values)
    if k in('h','s'):q=gg.agg(['mean','size']);G=q[q['size']>=3]['mean']
    else:q=gg.agg(['mean','size']);G=q[(q['size']>=2)&((q['mean']>=.9)|(q['mean']<=.1))]['mean'].round()
    TS[k]=pd.Series(names,index=names).map(s).fillna(pd.Series(sy.reindex(names).values,index=names).map(s));TG[k]=TS[k].fillna(pd.Series(gen,index=names).map(G))
print('coverage species',TG.notna().all(axis=1).mean().round(2),'direct',TS.notna().all(axis=1).mean().round(2))
used={x for z in A0.island_id.map(A0.drop_duplicates('island_id').set_index('island_id').l3).map(l2).unique() for x in d[d.l2.eq(z)].taxon_name}|set(A0.acc)
def tree(T):
    T=T[T.notna().all(axis=1)&T.index.isin(used)];rf=T.reindex(sorted(set(A0.acc)&set(T.index)));X_=(T-rf.mean())/rf.std();u,inv=np.unique(X_.round(6).to_numpy(),axis=0,return_inverse=True);inv=inv.ravel()
    H=linkage(u,'average');k=len(u);par=np.zeros(2*k-1,int);hh=np.zeros(2*k-1)
    for i,(p,q,dist,_) in enumerate(H):par[int(p)]=par[int(q)]=k+i;hh[k+i]=dist
    bl=hh[par]-hh;bl[-1]=0;paths=[]
    for t in range(k):
        q=t;z=[]
        while q!=2*k-2:z.append(q);q=par[q]
        paths.append(np.array(z,int))
    print('tree species',len(T),'distinct trait sets',k);return dict(zip(T.index,inv)),bl,paths
def FDv(ids,bl,paths):
    ids=set(ids)
    return bl[np.unique(np.concatenate([paths[q] for q in ids]))].sum() if ids else 0.
aa=m.join(c,how='inner').dropna();aa=aa[aa.area_km2.gt(0)].join(N.rename('N'),how='inner');aa=aa[aa.N>=50]
aa['x']=np.log10(aa.distance_to_continent_km+1);aa['la']=np.log10(aa.area_km2);aa['ln']=np.log10(aa.N)
il3=o.drop_duplicates('island_id').set_index('island_id').l3.reindex(aa.index);aa['L1']=il3.map(l1).astype(str);aa['L2']=il3.map(l2).astype(str)
byi=A0[A0.island_id.isin(aa.index)].groupby('island_id').acc.agg(list)
def fd(T,ses=True):
    ix,bl,pa=tree(T);PL={str(z):[ix[q] for q in g_.unique() if q in ix] for z,g_ in d.groupby('l2').taxon_name};R1=[];cache={}
    for i in aa.index:
        S=byi.get(i,[]);K=[ix[q] for q in S if q in ix]
        if len(S) and len(K)/len(S)<.6:continue
        f=FDv(K,bl,pa);e=np.nan;po=PL.get(aa.L2[i],[])
        if ses and len(K)>=5 and len(po)>=30 and len(K)<=.9*len(po):
            ky=(aa.L2[i],len(K))
            if ky not in cache:
                q=[FDv([po[z] for z in rng.choice(len(po),len(K),replace=False)],bl,pa) for _ in range(299)];cache[ky]=(np.mean(q),np.std(q))
            e=(f-cache[ky][0])/cache[ky][1]
        R1.append([i,len(S),f,e])
    return aa.join(pd.DataFrame(R1,columns='island_id nleg FD SES'.split()).set_index('island_id'),how='inner')

oraw=pd.read_pickle(native);INT=oraw[oraw.origin_status.eq('introduced')&oraw.wfam.eq('Fabaceae')&oraw.acc.notna()].drop_duplicates(['island_id','acc'])
INT=INT[INT.island_id.isin(aa.index)]
# trait table must also hold species that are only introduced in the data
miss=sorted(set(INT.acc)-set(TG.index));print('introduced species',INT.acc.nunique(),'outside native table',len(miss))
for k,sv in SR.items():
    gg=sv.groupby(sv.index.str.split().str[0].values).agg(['mean','size'])
    G=gg[gg['size']>=3]['mean'] if k in('h','s') else gg[(gg['size']>=2)&((gg['mean']>=.9)|(gg['mean']<=.1))]['mean'].round()
    for z in miss:TG.loc[z,k]=sv.get(z,G.get(z.split()[0],np.nan))
used|=set(INT.acc)

ix,bl,pa=tree(TG);byn=INT.groupby('island_id').acc.agg(list);RG='analysis_regime';V0=['la','ln']+PC;rows=[]
for i in aa.index:
    S,I=byi.get(i,[]),byn.get(i,[]);K=[ix[q] for q in S if q in ix];J=[ix[q] for q in I if q in ix]
    if (S and len(K)/len(S)<.6) or (I and len(J)/len(I)<.6):continue
    f0=FDv(K,bl,pa);rows.append([i,len(S),len(I),f0,FDv(K+J,bl,pa)])
P=aa.join(pd.DataFrame(rows,columns='island_id nn ni FDn FDa'.split()).set_index('island_id'),how='inner');mF=P.FDn.mean();P['FDn']*=100/mF;P['FDa']*=100/mF;P['gain']=P.FDa-P.FDn;P['lni']=np.log1p(P.ni);P['lnn']=np.log1p(P.nn);P['pac']=(P.L1=='6')*1.
O=[]
def reg(lab,q,y,ex=(),key='x'):
    b=pd.factorize(q.spatial_block)[0]
    if len(q)<40 or b.max()+1<12:O.append([lab,y,len(q),b.max()+1,np.nan,np.nan,np.nan]);return
    c=q[V0+list(ex)];X=pd.concat([q[['x']] if key=='x' else q[['x',key]].assign(x=lambda z:z.x-z.x.mean()),(c-c.mean())/c.std()],axis=1);X=X.loc[:,~X.columns.duplicated()]
    f=sm.OLS(q[y].astype(float),sm.add_constant(X)).fit(cov_type='cluster',cov_kwds={'groups':b});O.append([lab,y,len(q),b.max()+1,f.params[key],*f.conf_int().loc[key]])
T=P[P[RG].eq('tropical')];M=P[P[RG].eq('northern_midlatitude')]
for lab,q in (('tropics',T),('north',M)):
    reg(lab,q,'lni');reg(lab,q,'lnn');reg(lab,q,'FDn');reg(lab,q,'gain')
    reg(lab+', number of introduced held',q,'gain',['lni']);reg(lab+', native FD held',q,'gain',['FDn']);reg(lab+', both held',q,'gain',['lni','FDn'])
    reg(lab+', <=1000 km',q[q.distance_to_continent_km<=1000],'gain');reg(lab+', >30 km',q[q.distance_to_continent_km>30],'gain')
    n=q[q.L1!='6'];reg(lab+' without Pacific',n,'gain');reg(lab+' without Pacific',n,'lni')
reg('tropics, Pacific against rest',T,'gain',key='pac');reg('tropics, Pacific against rest',T,'lni',key='pac')
R_=pd.DataFrame(O,columns='panel outcome islands blocks estimate lower upper'.split());R_.round(4).to_csv(out,index=False);print(R_.round(2).to_string(index=False))
for lab,q in (('tropics',T),('north',M)):
    bi=pd.cut(q.distance_to_continent_km,[-1,30,300,1000,1e5]);print(lab,q.groupby(bi,observed=False)[['nn','ni','gain']].mean().round(1).assign(n=bi.value_counts(sort=False),pacific=q.groupby(bi,observed=False).pac.sum(),blocks=q.groupby(bi,observed=False).spatial_block.nunique()).to_string())
# function carried per introduced species: same number drawn from each region's introduced list
for lab,q in (('tropics',T),('north',M)):
    z=INT[INT.island_id.isin(q.index)];u=[ix[a] for a in z.acc.unique() if a in ix];nat=A0[A0.island_id.isin(q.index)];v=[ix[a] for a in nat.acc.unique() if a in ix]
    print(lab,'introduced species',len(u),'native',len(v),{k:(round(np.mean([FDv([p[a] for a in rng.choice(len(p),k,replace=False)],bl,pa) for _ in range(500)])*100/mF,1)) for p,k in ((u,5),(u,10))},'native draw',{k:round(np.mean([FDv([v[a] for a in rng.choice(len(v),k,replace=False)],bl,pa) for _ in range(500)])*100/mF,1) for k in (5,10)})
    g=TG.reindex(z.acc.unique()).dropna();print('  woody share introduced %.2f'%g.wood.mean(),'seed SD %.2f height SD %.2f'%(g.s.std(),g.h.std()))
# are the same introduced species used in both? and where are tropical-introduced natives from
a_,b_=set(INT[INT.island_id.isin(T.index)].acc),set(INT[INT.island_id.isin(M.index)].acc);print('introduced: tropics',len(a_),'north',len(b_),'shared',len(a_&b_))
for y in ('gain','lni'):
    q=P[P[RG].isin(['tropical','northern_midlatitude'])];print(y,'mean by regime and >1000 km',q.groupby([RG,q.distance_to_continent_km>1000])[y].mean().round(2).to_dict())
