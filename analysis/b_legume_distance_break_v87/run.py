import sys,re,numpy as np,pandas as pd
from pathlib import Path
# reuse the committed v86 loader (everything before its first panel run)
src=(Path(__file__).resolve().parents[1]/'b_legume_trait_gaps_v86'/'run.py').read_text().split('res=[];P=panel()')[0]
exec(src)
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
# all regions
a=m.join(c,how='inner').dropna();a=a[a.area_km2.gt(0)].join(N.rename('N'),how='inner');a=a[a.N>=50]
a['x']=np.log10(a.distance_to_continent_km+1);a['la']=np.log10(a.area_km2);a['ln']=np.log10(a.N)
oo=o[o.acc.notna()&o.island_id.isin(a.index)].drop_duplicates(['island_id','acc']);F=oo.groupby(['island_id','wfam']).size().unstack(fill_value=0)
a=a.join(100*F.div(F.sum(axis=1),axis=0));print(a.analysis_regime.value_counts().to_dict(),a.distance_to_continent_km.describe().round(0).to_dict())
test('P1 legume share, all',a,'Fabaceae','analysis_regime',loc=True)
# functional reach
PO=pools('l2');rows=[]
for i,xx in L.groupby('island_id'):
    K=[s for s in xx.acc if s in Z.index];r=l2[xx.l3.iloc[0]];po=PO.get(r,[])
    if len(K)<8 or len(K)/len(xx)<.6 or len(po)<60 or len(K)>.9*len(po):continue
    D2=np.sqrt(((Z.loc[po].to_numpy()[:,None]-Z.loc[K].to_numpy()[None])**2).sum(2)).min(1);rows.append([i,str(r),*[100*(D2<=q).mean() for q in (.25,.5,1)]])
P=pd.DataFrame(rows,columns='island_id pool r25 r50 r100'.split()).set_index('island_id').join(g,how='inner');P['x']=P.li
test('P2 functional reach 0.5 SD, north-mid',P,'r50','pool',loc=True)
for rg in ['northern_midlatitude','tropical']:test('P1 '+rg,a[a.analysis_regime.eq(rg)],'Fabaceae',None)
nr=['la']+PC
test('P1 no richness control',a,'Fabaceae','analysis_regime',nr);test('P2 no richness control',P,'r50','pool',nr)
test('P2 0.25 SD',P,'r25','pool');test('P2 1 SD',P,'r100','pool');test('P1 >10 km',a[a.distance_to_continent_km>10],'Fabaceae','analysis_regime')
for fm in [q for q in F.sum().sort_values(ascending=False).index if q!='Fabaceae'][:8]:test('share '+fm,a,fm,'analysis_regime')
R_=pd.DataFrame(RES);R_.round(4).to_csv(out,index=False);print(R_.round(3).to_string(index=False))
for nme,dd,yy,fe in [('P1',a,'Fabaceae','analysis_regime'),('P2',P,'r50','pool')]:
    dd=dd.dropna(subset=[yy]);C=dd[['la','ln']+PC];X=np.column_stack([np.ones(len(dd)),(C-C.mean())/C.std(),pd.get_dummies(dd[fe],drop_first=True).to_numpy(float)])
    bi=pd.cut(dd.distance_to_continent_km,[-1,3,10,30,100,300,1000,1e5]);DD=pd.get_dummies(bi).to_numpy(float);b=np.linalg.lstsq(np.column_stack([DD,X[:,1:]-X[:,1:].mean(0)]),dd[yy].to_numpy(float),rcond=None)[0][:7]
    print(nme,pd.DataFrame({'n':bi.value_counts(sort=False),'blocks':dd.groupby(bi,observed=False).spatial_block.nunique(),'raw':dd.groupby(bi,observed=False)[yy].mean().round(2),'adj':b.round(2)}).to_string())
