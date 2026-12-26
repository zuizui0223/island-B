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


import zipfile,geopandas as gpd
oraw=pd.read_pickle(native);INT=oraw[oraw.origin_status.eq('introduced')&oraw.wfam.eq('Fabaceae')&oraw.acc.notna()].drop_duplicates(['island_id','acc'])
INT=INT[INT.island_id.isin(aa.index)]
# trait table must also hold species that are only introduced in the data
miss=sorted(set(INT.acc)-set(TG.index));print('introduced species',INT.acc.nunique(),'outside native table',len(miss))
for k,sv in SR.items():
    gg=sv.groupby(sv.index.str.split().str[0].values).agg(['mean','size'])
    G=gg[gg['size']>=3]['mean'] if k in('h','s') else gg[(gg['size']>=2)&((gg['mean']>=.9)|(gg['mean']<=.1))]['mean'].round()
    for z in miss:TG.loc[z,k]=sv.get(z,G.get(z.split()[0],np.nan))
used|=set(INT.acc)

GF=Path(sys.argv[9]);rd=lambda n:pd.read_csv(GF/f'glonaf_{n}.csv',dtype=str,keep_default_na=False,encoding='utf-8-sig')
fl,tx,rgn=rd('flora2'),rd('taxon_wcvp'),rd('region');print('taxon columns',list(tx.columns));print('region columns',list(rgn.columns));print('status',fl.status.value_counts().to_dict())
nid=lambda x:x.str.strip().str.replace(r'\.0+$','',regex=True)
fl=fl[fl.status.str.lower().str.strip().isin(['naturalized','naturalised','invasive'])];tx['id']=nid(tx['id']);tx=tx.drop_duplicates('id',keep=False).set_index('id')
A0names=set(TG.index)
hit={k:tx[k].str.strip().isin(A0names).sum() for k in tx.columns};print('names found by column',{k:int(v) for k,v in hit.items() if v})
pref=[k for k in tx.columns if 'accepted' in k.lower() and hit[k]>100];col=max(pref or list(hit),key=lambda k:hit[k]);print('name column',col)
fl['sp']=nid(fl.taxon_wcvp_id).map(tx[col].str.strip());fl['rid']=nid(fl.region_id);fl=fl[fl.sp.isin(A0names)]
rgn['id']=nid(rgn['id']);oc=[k for k in rgn.columns if k.lower()=='objidsic'][0];rgn['ob']=nid(rgn[oc]);rgn=rgn[~rgn.ob.isin(['','NA'])]
z=GF/'glonaf_2024_regions.zip';shp=[n for n in zipfile.ZipFile(z).namelist() if n.lower().endswith('.shp')][0];G=gpd.read_file(f'zip://{z}!{shp}').to_crs(4326);gc=[k for k in G.columns if k.lower()=='objidsic'][0];G['ob']=nid(G[gc].astype(str));G=G[['ob','geometry']].dissolve('ob').reset_index();G['geometry']=G.geometry.buffer(0);G['km2']=G.to_crs(6933).area/1e6
ob2={}
for a_,b_ in zip(rgn.ob,rgn.id):ob2.setdefault(a_,[]).append(b_)
ll=pd.read_csv(met).drop_duplicates('island_id').set_index('island_id')[['island_latitude','island_longitude']].reindex(aa.index)
pt=gpd.GeoDataFrame({'island_id':ll.index},geometry=gpd.points_from_xy(ll.island_longitude,ll.island_latitude).buffer(.1),crs=4326)
J=gpd.sjoin(pt,G,predicate='intersects');withsp=set(fl.rid)
natr=fl.groupby('rid').sp.agg(set).to_dict()
def lists(mx):
    r={}
    for i,ob,km in zip(J.island_id,J.ob,J.km2):
        if km>mx:continue
        for q in ob2.get(ob,[]):
            if q in natr:r.setdefault(i,set()).update(natr[q])
    return r
LS=lists(1e12);LS2=lists(5e4);print('islands with a GloNAF list',len(LS),'small regions',len(LS2))
ix,bl,pa=tree(TG);byn=INT.groupby('island_id').acc.agg(list);RG='analysis_regime';V0=['la','ln']+PC;O=[]
def panel(ls):
    rows=[]
    for i in aa.index:
        if i not in ls:continue
        S,I=byi.get(i,[]),byn.get(i,[]);Nz=[q for q in I if q in ls[i]]
        cov_ok=lambda v:not v or sum(q in ix for q in v)/len(v)>=.6
        if not (cov_ok(S) and cov_ok(I)):continue
        K=[ix[q] for q in S if q in ix];f0=FDv(K,bl,pa);rows.append([i,len(S),len(I),len(Nz),f0,FDv(K+[ix[q] for q in I if q in ix],bl,pa),FDv(K+[ix[q] for q in Nz if q in ix],bl,pa)])
    P=aa.join(pd.DataFrame(rows,columns='island_id nn ni nz FDn FDall FDnat'.split()).set_index('island_id'),how='inner');mF=P.FDn.mean()
    for y in ['FDn','FDall','FDnat']:P[y]*=100/mF
    P['gain_all']=P.FDall-P.FDn;P['gain_nat']=P.FDnat-P.FDn;P['lnz']=np.log1p(P.nz);return P
def reg(lab,q,y):
    b=pd.factorize(q.spatial_block)[0]
    if len(q)<40 or b.max()+1<15:print(lab,y,'too few',len(q));return
    X=pd.concat([q[['x']],(q[V0]-q[V0].mean())/q[V0].std()]+([pd.get_dummies(q[RG],drop_first=True,dtype=float)] if q[RG].nunique()>1 else []),axis=1)
    f=sm.OLS(q[y].astype(float),sm.add_constant(X)).fit(cov_type='cluster',cov_kwds={'groups':b});lo,hi=f.conf_int().loc['x'];O.append([lab,y,len(q),b.max()+1,f.params.x,lo,hi])
P=panel(LS);print('retained',P[RG].value_counts().to_dict(),'introduced records',int(P.ni.sum()),'naturalized',int(P.nz.sum()))
T=P[P[RG].eq('tropical')];Nn=P[P[RG].eq('northern_midlatitude')]
for y in ['gain_nat','gain_all','FDn','FDnat','lnz']:reg('TROPICS (decision: gain_nat)' if y=='gain_nat' else 'tropics',T,y)
for y in ['gain_nat','gain_all']:reg('north',Nn,y);reg('all',P,y)
P2=panel(LS2);reg('tropics, GloNAF regions <=50,000 km2',P2[P2[RG].eq('tropical')],'gain_nat')
for k in sorted(T.L1.unique()):reg('tropics without level-1 '+k,T[T.L1!=k],'gain_nat')
q=P[P[RG].isin(['tropical','northern_midlatitude'])].copy();q['t']=(q[RG]=='tropical')*1.;q['tx']=q.t*(q.x-q.x.mean());X=sm.add_constant(pd.concat([q[['x']+V0+['t','tx']]]+[(q[[v]]*q[['t']].values).add_suffix('_t') for v in V0],axis=1));f=sm.OLS(q.gain_nat,X).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(q.spatial_block)[0]});O.append(['tropics minus north','gain_nat',len(q),q.spatial_block.nunique(),f.params.tx,*f.conf_int().loc['tx']])
R_=pd.DataFrame(O,columns='panel outcome islands blocks slope lower upper'.split());R_.round(4).to_csv(out,index=False);print(R_.round(2).to_string(index=False))
for lab,q in [('tropics',T),('all',P)]:
    bi=pd.cut(q.distance_to_continent_km,[-1,30,300,1000,1e5]);DD=pd.get_dummies(bi).to_numpy(float);X=((q[V0]-q[V0].mean())/q[V0].std()).to_numpy()
    if lab=='all':
        e=pd.get_dummies(q[RG],drop_first=True).to_numpy(float);X=np.column_stack([X,e-e.mean(0)])
    print(lab);print(pd.DataFrame({'n':bi.value_counts(sort=False).values,'native_raw':q.groupby(bi,observed=False).nn.mean().values,'intro_raw':q.groupby(bi,observed=False).ni.mean().values,'natz_raw':q.groupby(bi,observed=False).nz.mean().values,**{y:np.linalg.lstsq(np.column_stack([DD,X]),q[y].to_numpy(float),rcond=None)[0][:4] for y in ['FDn','FDnat','FDall']}},index=[str(z) for z in bi.cat.categories]).round(1).to_string())
