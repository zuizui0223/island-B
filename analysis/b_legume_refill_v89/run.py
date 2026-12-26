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

from shapely.geometry import shape,Point
from shapely.ops import unary_union,nearest_points
from shapely import STRtree
oraw=pd.read_pickle(native);INT=oraw[oraw.origin_status.eq('introduced')&oraw.wfam.eq('Fabaceae')&oraw.acc.notna()].drop_duplicates(['island_id','acc'])
INT=INT[INT.island_id.isin(aa.index)]
# trait table must also hold species that are only introduced in the data
miss=sorted(set(INT.acc)-set(TG.index));print('introduced species',INT.acc.nunique(),'outside native table',len(miss))
for k,sv in SR.items():
    gg=sv.groupby(sv.index.str.split().str[0].values).agg(['mean','size'])
    G=gg[gg['size']>=3]['mean'] if k in('h','s') else gg[(gg['size']>=2)&((gg['mean']>=.9)|(gg['mean']<=.1))]['mean'].round()
    for z in miss:TG.loc[z,k]=sv.get(z,G.get(z.split()[0],np.nan))
used|=set(INT.acc)
ge=json.load(open(geoj))['features'];l3n=[{a_.upper():b_ for a_,b_ in f['properties'].items()}['LEVEL3_COD'] for f in ge];GE=[shape(f['geometry']).buffer(0) for f in ge]
U_=unary_union([q.buffer(.02) for q in GE]);big=[q for q in U_.geoms if q.area>400];print('continental blocks',[round(q.area) for q in big])
# a level-3 area is continental when most of its land lies on a continental block
con=[i for i,q in enumerate(GE) if l3n[i]!='ANT' and sum(q.intersection(b_).area for b_ in big)>.5*q.area];CG=[GE[i].simplify(.02) for i in con];print('continental areas',len(con))
ll=pd.read_csv(met).drop_duplicates('island_id').set_index('island_id')[['island_latitude','island_longitude']]
def hav(a1,o1,a2,o2):
    a1,o1,a2,o2=map(np.radians,(a1,o1,a2,o2));return 12742*np.arcsin(np.sqrt(np.sin((a2-a1)/2)**2+np.cos(a1)*np.cos(a2)*np.sin((o2-o1)/2)**2))
def near(la,lo):
    best=(1e9,None)
    for dx in (-360,0,360):
        p=Point(lo+dx,la)
        ds=[(q.distance(p),i) for i,q in enumerate(CG)]
        for _,i in sorted(ds)[:8]:
            z=nearest_points(CG[i],p)[0];k=hav(la,lo,z.y,z.x)
            if k<best[0]:best=(k,l3n[con[i]])
    return best
nr={i:near(ll.island_latitude[i],ll.island_longitude[i]) for i in aa.index};aa['ML2']=[str(l2[nr[i][1]]) for i in aa.index];aa['chk']=[nr[i][0] for i in aa.index]
print('distance check, rank correlation',aa[['chk','distance_to_continent_km']].corr('spearman').iloc[0,1].round(3))
ix,bl,pa=tree(TG);T0=TG[TG.notna().all(axis=1)&TG.index.isin(used)];rf=T0.reindex(sorted(set(A0.acc)&set(T0.index)));ZZ=((T0-rf.mean())/rf.std());UV=np.zeros((len(pa),4))
for a_,i in ix.items():UV[i]=ZZ.loc[a_].to_numpy()
PM={str(z):np.array([ix[q] for q in g_.unique() if q in ix]) for z,g_ in d.groupby('l2').taxon_name}
from scipy.spatial.distance import cdist
Dm={z:cdist(UV[v],UV) for z,v in PM.items() if z in set(aa.ML2)}
byn=INT.groupby('island_id').acc.agg(list);rows=[];cl_=[]
for i in aa.index:
    S,I=byi.get(i,[]),byn.get(i,[]);K=[ix[q] for q in S if q in ix];J=[ix[q] for q in I if q in ix]
    if (len(S) and len(K)/len(S)<.6) or (len(I) and len(J)/len(I)<.6):continue
    f0,f1=FDv(K,bl,pa),FDv(K+J,bl,pa);po=PM.get(aa.ML2[i],np.array([],int));r_=dict(island_id=i,nn=len(S),ni=len(I),FDn=f0,FDa=f1)
    if len(J)>=3 and len(K)>=1 and len(po)>=60:
        M=Dm[aa.ML2[i]];b0=M[:,K].min(1);bj=M[:,J].min(1);sp=set(S)|set(I)
        cand=np.array([ix[q] for q in d[d.l2.astype(str).eq(aa.ML2[i])].taxon_name.unique() if q in ix and q not in sp]) if (aa.ML2[i],) else None
        dr=[M[:,rng.choice(cand,len(J),replace=False)].min(1) for _ in range(199)]
        for t_,n_ in ((.25,'25'),(.5,'50'),(1,'100')):
            r_['r0_'+n_]=100*(b0<=t_).mean();r_['gi_'+n_]=100*((b0<=t_)|(bj<=t_)).mean()-r_['r0_'+n_];r_['gr_'+n_]=np.mean([100*((b0<=t_)|(q<=t_)).mean() for q in dr])-r_['r0_'+n_];r_['eff_'+n_]=r_['gi_'+n_]-r_['gr_'+n_]
        near_n=cdist(UV[J],UV[K]).min(1)<=.5;near_p=M[:,J].min(0)<=.5
        r_.update(red=100*near_n.mean(),res=100*(~near_n&near_p).mean(),new=100*(~near_n&~near_p).mean())
        for c_,k in enumerate(['h','s','wood','sym']):r_['d_'+k]=UV[J,c_].mean()-UV[K,c_].mean()
    rows.append(r_)
P=aa.join(pd.DataFrame(rows).set_index('island_id'),how='inner');mF=P.FDn.mean();P['gain']=100*(P.FDa-P.FDn)/mF;P['FDn']*=100/mF;P['FDa']*=100/mF;P['lni']=np.log1p(P.ni);P['lnn']=np.log1p(P.nn)
print('islands',len(P),'P2 islands',P.eff_50.notna().sum(),'pools',P[P.eff_50.notna()].ML2.nunique());RG='analysis_regime';V0=['la','ln']+PC;O=[]
def reg(lab,q,y,a=.05,fe=True):
    q=q.dropna(subset=[y]);b=pd.factorize(q.spatial_block)[0]
    if len(q)<40 or b.max()+1<15:print(lab,y,'too few',len(q));return
    X=pd.concat([q[['x']],(q[V0]-q[V0].mean())/q[V0].std()]+([pd.get_dummies(q[RG],drop_first=True,dtype=float)] if fe and q[RG].nunique()>1 else []),axis=1)
    f=sm.OLS(q[y].astype(float),sm.add_constant(X)).fit(cov_type='cluster',cov_kwds={'groups':b});lo,hi=f.conf_int(a).loc['x'];O.append(['slope',lab,y,len(q),b.max()+1,f.params.x,lo,hi,1-a])
def mean(lab,q,y,a=.05):
    q=q.dropna(subset=[y]);b=pd.factorize(q.spatial_block)[0]
    if len(q)<20 or b.max()+1<8:print(lab,y,'too few',len(q));return
    f=sm.OLS(q[y].astype(float),np.ones(len(q))).fit(cov_type='cluster',cov_kwds={'groups':b});lo,hi=f.conf_int(a).to_numpy()[0] if hasattr(f.conf_int(a),'to_numpy') else f.conf_int(a)[0];O.append(['mean',lab,y,len(q),b.max()+1,f.params.iloc[0],lo,hi,1-a])
reg('PRIMARY P1',P,'gain',.025);mean('PRIMARY P2',P,'eff_50',.025)
far=P[P.distance_to_continent_km>1000];nea=P[P.distance_to_continent_km<=30]
for y in ['FDn','FDa','lnn','lni','eff_50','red','res','new']:reg('all',P,y)
for y in ['eff_25','eff_100','r0_50','gi_50','gr_50']:mean('all',P,y)
for lab,q in [('<=30 km',nea),('>1000 km',far)]:
    for y in ['r0_50','gi_50','gr_50','eff_50','red','res','new','d_h','d_s','d_wood','d_sym']:mean(lab,q,y)
for z in ['northern_midlatitude','tropical','southern_extratropical']:
    q=P[P[RG].eq(z)];reg(z,q,'gain');mean(z,q,'eff_50');reg(z,q,'FDn');reg(z,q,'FDa')
R_=pd.DataFrame(O,columns='kind panel outcome islands blocks estimate lower upper level'.split());R_.round(4).to_csv(out,index=False);print(R_.round(2).to_string(index=False))
bi=pd.cut(P.distance_to_continent_km,[-1,30,300,1000,1e5]);DD=pd.get_dummies(bi).to_numpy(float);X=np.column_stack([(P[V0]-P[V0].mean())/P[V0].std(),pd.get_dummies(P[RG],drop_first=True).to_numpy(float)]);X=X-X.mean(0)
T_={y:np.linalg.lstsq(np.column_stack([DD,X]),P[y].to_numpy(float),rcond=None)[0][:4] for y in ['lnn','lni','FDn','FDa']};T_['lnn']=np.expm1(T_['lnn']);T_['lni']=np.expm1(T_['lni'])
print(pd.DataFrame({'n':bi.value_counts(sort=False).values,**T_},index=[str(q) for q in bi.cat.categories]).round(1).to_string())
q=INT[INT.island_id.isin(far.index)].groupby('acc').size().sort_values(ascending=False);print('commonest introduced beyond 1000 km',q.head(12).to_dict())
