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

import re
from patsy import dmatrix,build_design_matrices
AN=Path(__file__).resolve().parents[1];t9=(AN/'b_legume_nodulation_v59/run.py').read_text();t2=(AN/'b_legume_native_introduced_v62/run.py').read_text()
NON=set(re.search(r'NON=set\("""(.*?)"""',t9,re.S).group(1).split())|set(re.search(r"NEW=OLD\|set\('(.*?)'",t2).group(1).split());UN=set(re.search(r'UNSURE=set\("(.*?)"',t9).group(1).split())|{'Pickeringia'}
RG='analysis_regime';V0=['la','ln']+PC;cl2=lambda a:(None if a.split()[0] in UN else a.split()[0] not in NON)
byn=INT.groupby('island_id').acc.agg(list)
rec=[]
for i in aa.index:
    if i not in LS:continue
    S,I=byi.get(i,[]),byn.get(i,[]);Z_=[q for q in I if q in LS[i]];c_=lambda v,k:sum(cl2(q) is k for q in v)
    rec.append([i,c_(S,True),c_(Z_,True),c_(I,True),c_(S,False),c_(I,False)])
P=aa.join(pd.DataFrame(rec,columns='island_id n_nod z_nod i_nod n_non i_non'.split()).set_index('island_id'),how='inner')
ot=oraw[oraw.wfam.ne('Fabaceae')&oraw.acc.notna()&oraw.island_id.isin(P.index)].drop_duplicates(['island_id','acc']);ot=ot.groupby(['island_id','origin_status']).size().unstack(fill_value=0);P['n_oth']=ot['native'].reindex(P.index).fillna(0);P['i_oth']=ot['introduced'].reindex(P.index).fillna(0)
O=[];CU={}
def go(lab,q,a,b,mn=5,cross=False,brk=False):
    q=q[(q[a]+q[b])>=mn].copy();g_=pd.factorize(q.spatial_block)[0]
    if len(q)<60 or g_.max()+1<20:print(lab,'support fails',len(q),g_.max()+1);return
    C=(q[V0]-q[V0].mean())/q[V0].std();F=pd.get_dummies(q[RG],drop_first=True,dtype=float) if q[RG].nunique()>1 else pd.DataFrame(index=q.index);Y=q[[b,a]].to_numpy(float)
    f=sm.GLM(Y,sm.add_constant(pd.concat([q[['x']],C,F],axis=1)),family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':g_});lo,hi=f.conf_int().loc['x'];r=dict(test=lab,islands=len(q),blocks=g_.max()+1,slope=f.params.x,lower=lo,upper=hi)
    B0=dmatrix('cr(x,df=3)-1',{'x':q.x.to_numpy()},return_type='dataframe');di=B0.design_info;gx=np.linspace(q.x.quantile(.02),q.x.quantile(.98),60);H=np.asarray(build_design_matrices([di],{'x':gx})[0]);W=np.column_stack([C,F]);W=W-W.mean(0)
    def curve(ii):
        X=np.column_stack([np.asarray(B0)[ii],W[ii]]);X=X[:, :];k=sm.GLM(Y[ii],X,family=sm.families.Binomial()).fit(maxiter=50);p=np.asarray(k.params);e=W@p[3:];return np.array([(1/(1+np.exp(-(z@p[:3]+e)))).mean() for z in H])
    cu=curve(np.arange(len(q)));up=np.flatnonzero((cu[1:]>=.5)&(cu[:-1]<.5));r['cross_km']=10**gx[up[0]+1]-1 if len(up) else np.nan;r['near_share']=100*cu[0];r['far_share']=100*cu[-1]
    CU[lab]={round(10**gx[k]-1):round(100*cu[k],1) for k in range(0,60,8)}
    if cross:
        gr=[np.flatnonzero(g_==k) for k in range(g_.max()+1)];rng2=np.random.default_rng(93);cc=[];nb=0
        for _ in range(500):
            try:c1=curve(np.concatenate([gr[k] for k in rng2.integers(0,len(gr),len(gr))]))
            except Exception:continue
            nb+=1;u=np.flatnonzero((c1[1:]>=.5)&(c1[:-1]<.5))
            if len(u):cc.append(10**gx[u[0]+1]-1)
        r['cross_found_pct']=100*len(cc)/nb
        if cc:r['cross_lo'],r['cross_hi']=np.percentile(cc,[2.5,97.5])
    if brk:
        q['share']=100*q[b]/(q[a]+q[b]);n0=len(RES);test(lab,q,'share',None)
        if len(RES)>n0:r['break_P']=RES[-1]['P'];r['break_km']=RES[-1]['km'];r['break_form']=RES[-1]['best'];r['break_effect']=RES[-1]['effect']
    O.append(r)
T=P[P[RG].eq('tropical')];N_=P[P[RG].eq('northern_midlatitude')]
go('PRIMARY tropics, naturalized N-fixers',T,'n_nod','z_nod',cross=True,brk=True)
go('tropics, all introduced N-fixers',T,'n_nod','i_nod',cross=True,brk=True)
go('tropics without Pacific, naturalized',T[T.L1!='6'],'n_nod','z_nod',cross=True)
go('north, naturalized',N_,'n_nod','z_nod',cross=True,brk=True);go('all regions, naturalized',P,'n_nod','z_nod',cross=True)
go('tropics, non-nodulating legumes, all introduced',T,'n_non','i_non')
kp=T[(T.n_nod+T.i_nod)>=5];go('tropics, other families, same islands',kp,'n_oth','i_oth')
R_=pd.DataFrame(O);R_.round(4).to_csv(out,index=False);pd.set_option('display.width',250);print(R_.round(3).to_string(index=False))
for k,v in CU.items():print(k,v)
for lab,q in [('tropics',T),('north',N_)]:
    bi=pd.cut(q.distance_to_continent_km,[-1,30,100,300,1000,2000,1e5]);print(lab);print(q.groupby(bi,observed=False)[['n_nod','z_nod','i_nod','n_oth','i_oth']].mean().round(1).assign(n=bi.value_counts(sort=False),blocks=q.groupby(bi,observed=False).spatial_block.nunique()).to_string())
# legumes against the rest of the flora on the same islands
q=kp.copy();g_=pd.factorize(q.spatial_block)[0];C=sm.add_constant(pd.concat([q[['x']],(q[V0]-q[V0].mean())/q[V0].std()],axis=1));lo=lambda b,a:np.log((q[b]+.5)/(q[a]+.5));f=sm.OLS(lo('i_nod','n_nod')-lo('i_oth','n_oth'),C).fit(cov_type='cluster',cov_kwds={'groups':g_});print('N-fixing legumes minus other families, log odds slope',round(f.params.x,2),f.conf_int().loc['x'].round(2).tolist(),'at mean',round(f.params['const']+f.params.x*q.x.mean(),2),'islands',len(q))
