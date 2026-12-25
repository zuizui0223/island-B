"""Stage 1: run only relative to frozen v9 prep.py; export aggregate CSV, not rows."""
import argparse, hashlib, itertools, json, pickle
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import gammaln
from scipy.stats import t

F=gammaln(np.arange(2236)+1)
def miss(N,K,n):
    k=np.minimum(K,N-n)
    return np.where(K>N-n,0,np.exp(F[N-k]-F[N-k-n]-F[N]+F[N-n]))

def perm_null(N,K,n,seed,draws=512):
    rng=np.random.default_rng(seed)
    total=np.ones((draws,K.shape[1]))
    movable=np.zeros(len(N),bool)
    for c in np.unique(N):
        ix=np.flatnonzero(N==c); a=n[ix]; b=K[ix]
        if np.unique(a).size>1: movable[ix]=True
        if c==1:
            total*=miss(len(ix),b.sum(0),a.sum())
        elif np.unique(a).size==1:
            total*=miss(c,b,a[:,None]).prod(0)
        else:
            # Independent random uniform permutations; analytic conditional species draw.
            p=a[np.argsort(rng.random((draws,len(ix))),axis=1)]
            # For each unique draw count, evaluate conditional zero probability.
            q=np.ones_like(total)
            for j in range(len(ix)):
                v=miss(c,b[j][None,:],p[:,j,None])
                q*=v
            total*=q
    return total.mean(0), ((n>0)&movable).sum()/(n>0).sum(), n[movable].sum()/n.sum()

def fixture():
    N=np.array([2,2,1,1]); n=np.array([2,0,1,0]); K=np.array([[2,1],[0,1],[1,0],[0,1]])
    exact=np.mean([miss(N[:,None],K,np.array([a,b,c,d])[:,None]).prod(0)
                   for a,b in [(2,0),(0,2)] for c,d in [(1,0),(0,1)]],axis=0)
    z,m,s=perm_null(N,K,n,201,32768)
    np.testing.assert_allclose(z,exact,atol=.01,rtol=0)
    assert m==1 and s==1
    q,m,s=perm_null(N,K,np.array([1,1,1,1]),201,5)
    np.testing.assert_allclose(q,miss(N[:,None],K,1).prod(0),atol=1e-12)
    assert m==s==0

def fit(v,X,keys,term):
    v=np.asarray(v,float); X=np.asarray(X,float)
    ok=np.isfinite(v)&np.isfinite(X).all(1)
    v=v[ok]; X=X[ok]
    if len(v)<=X.shape[1] or np.linalg.matrix_rank(X)<X.shape[1]: return None
    P=np.linalg.pinv(X); b=P@v
    h=(v-X@b)*P[term]
    ss=[]; jj=[]
    for key in keys:
        u=pd.Series(h).groupby(np.asarray(key)[ok]).sum().to_numpy()
        if len(u)<2:return None
        ss.append(np.sqrt((u@u)*len(u)/(len(u)-1))); jj.append(len(u))
    delta=max(ss)*t.ppf(.975,min(jj)-1)
    return [len(v),*jj,float(b[term]),float(b[term]-delta),float(b[term]+delta)]

def standard(a):
    a=np.asarray(a,float)
    return (a-np.nanmean(a))/np.nanstd(a) if np.nanstd(a)>0 else np.zeros_like(a)

def run(p,out):
    ids,adj,rare,common,flor,focus,donors,gift,env,alt=pickle.load(open(p,'rb'))
    cols=np.where(rare|common)[0]; R=rare[cols]; A=(adj-np.eye(100))[:,cols].astype(int)
    rows=[]
    for i in focus:
        S=sorted(set().union(*(gift.get(j,set()) for j in donors[i])))
        T=flor[i]; y=np.array([s in T for s in S])
        g=pd.factorize(np.array([s.split()[0] for s in S]))[0]
        N=len(S); n=y.sum()
        Ng=np.bincount(g); ng=np.bincount(g[y],minlength=len(Ng))
        x=A[[ids[s] for s in S]]; K=x.sum(0); keep=K>0
        Kg=np.zeros((len(Ng),x.shape[1]),int); np.add.at(Kg,g,x)
        # no-hit probabilities
        obs=(x[y].sum(0)==0).astype(float)
        uni=miss(N,K,n); fixed=miss(Ng[:,None],Kg,ng[:,None]).prod(0)
        a,mobg,mobs=perm_null(Ng,Kg,ng,int.from_bytes(hashlib.sha256(f"202612251:{i}".encode()).digest()[:8],"big"))
        b,_,_=perm_null(Ng,Kg,ng,int.from_bytes(hashlib.sha256(f"202612252:{i}".encode()).digest()[:8],"big"))
        new=(a+b)/2
        def metrics(key,v,scale=1):
            r=v[keep&R].mean()*scale;c=v[keep&~R].mean()*scale
            return {key+'_rare':r,key+'_common':c,key+'_diff':r-c}
        hhi=(Kg**2).sum(0)/np.maximum(K,1)**2
        # E sum K_g^2 / K^2 under uniform K-species allocation.
        exp_hhi=1/np.maximum(K,1)+(K-1)/np.maximum(K,1)*(Ng*(Ng-1)).sum()/(N*(N-1))
        exc=hhi-exp_hhi
        d=dict(island=i,region=env.at[i,'analysis_regime'],block=env.at[i,'spatial_block'],source=donors[i][0],
               N=N,retained=n/N,missing_genus=1-(ng>0).mean(),movable_genera=mobg,movable_species=mobs)
        for key,v,scale in [('support',K,1),('support_genus',(Kg>0).sum(0),1),('effective_genus',1/np.maximum(hhi,1e-12),1),
                            ('effective_per_species',1/np.maximum(hhi*K,1e-12),1),('hhi',hhi,1),('excess_hhi',exc,1),
                            ('observed',obs,100),('uniform',uni,100),('fixed_residual',obs-fixed,100),
                            ('uniform_residual',obs-uni,100),('identity_null',new,100),('identity_increment',new-uni,100),
                            ('identity_residual',obs-new,100),('seed_difference',a-b,100)]: d.update(metrics(key,v,scale))
        # Fixed reference profiles, island-local association rather than pseudo-replicating islands.
        X=np.c_[np.ones(keep.sum()),standard(np.log(K[keep])),R[keep],standard(exc[keep])]
        d['concentration_slope']=float(np.linalg.lstsq(X,100*(obs-uni)[keep],rcond=None)[0][-1]) if np.linalg.matrix_rank(X)==4 else np.nan
        for k in ['log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4']:
            d[k]=env.at[i,k]
        rows.append(d)
        if len(rows)%100==0:print('processed',len(rows),flush=True)
    df=pd.DataFrame(rows)
    assert df.region.value_counts().to_dict()=={'northern_midlatitude':742,'tropical':106}
    fields=['observed_diff','uniform_diff','fixed_residual_diff']
    target={'northern_midlatitude':[18.97334741794134,18.986427120885036,.2726531553636433],'tropical':[29.15478675547901,24.734456157229918,-0.140368742552126]}
    for reg,d in df.groupby('region'):
        np.testing.assert_allclose(d[fields].mean(),target[reg],atol=1e-8,rtol=0)
    agg=[]
    metrics=[k for k in df.columns if k.endswith(('_rare','_common','_diff'))]+['movable_genera','movable_species','missing_genus','concentration_slope']
    for reg,d in df.groupby('region'):
        for k in metrics:
            v=fit(d[k],np.ones((len(d),1)),[d.block,d.source],0)
            if v:agg.append([reg,k,'mean',*v])
        a=standard(d.missing_genus);b=standard(d.excess_hhi_diff)
        X=np.c_[np.ones(len(d)),a,b,a*b,standard(np.log(d.N)),standard(d.retained),*[standard(d[k]) for k in ['log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4']]]
        for j,term in enumerate(['missing_genus','concentration','interaction'],1):
            v=fit(d.uniform_residual_diff,X,[d.block,d.source],j)
            if v:agg.append([reg,'uniform_residual_diff',term,*v])
    for k in metrics:
        X=np.c_[np.ones(len(df)),df.region.eq('tropical')]
        v=fit(df[k],X,[df.block,df.source],1)
        if v:agg.append(['tropical_minus_north',k,'mean',*v])
    p=pd.DataFrame(agg,columns='region metric term islands blocks sources estimate lower upper'.split())
    p.to_csv(out,index=False)
    print(p.query("term=='mean' and metric in ['observed_diff','uniform_diff','identity_null_diff','identity_increment_diff','identity_residual_diff','fixed_residual_diff','hhi_diff','excess_hhi_diff','support_genus_diff','movable_genera','movable_species','concentration_slope']").to_string(index=False))

if __name__=='__main__':
    fixture()
    a=argparse.ArgumentParser();a.add_argument('--private-pickle',type=Path);a.add_argument('--output',type=Path);args=a.parse_args()
    if args.private_pickle:
        assert args.output and not args.output.exists()
        run(args.private_pickle,args.output)
    else:print('Synthetic genus permutation checks passed.')
