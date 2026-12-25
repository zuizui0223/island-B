"""Step 1: randomly degrade northern recorded candidate/shared depth, aggregate only."""
import argparse, hashlib, importlib.util, os, pickle, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
p=Path(__file__).resolve().parents[1]/'b_genus_structure_v47'/'run.py'
if not p.exists():p=Path(__file__).resolve().parents[2]/'v47/code/run.py'
spec=importlib.util.spec_from_file_location('v47',p);v47=importlib.util.module_from_spec(spec);spec.loader.exec_module(v47)
ARCHIVE='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
REPS=64; DRAWS=128; BOOT=2000
def gap(q,R,k):return 100*(q[k&R].mean()-q[k&~R].mean())
def null_fast(N,K,n,rng,draws):
    total=np.ones((draws,K.shape[1]))
    for c in np.unique(N):
        ix=np.flatnonzero(N==c);a=n[ix];b=K[ix]
        if c==1:total*=v47.miss(len(ix),b.sum(0),a.sum())
        elif np.unique(a).size==1:total*=v47.miss(c,b,a[:,None]).prod(0)
        else:
            vals=np.unique(a);lookup=np.stack([v47.miss(c,b,t) for t in vals],axis=1)
            p=a[np.argsort(rng.random((draws,len(ix))),axis=1)]
            ind=np.searchsorted(vals,p)
            for j in range(len(ix)):total*=lookup[j,ind[:,j],:]
    return total.mean(0)
def endpoint(x,g,y,R,rng,draws=DRAWS):
    N=len(y);n=y.sum();K=x.sum(0);k=K>0
    if not (np.any(k&R) and np.any(k&~R)):return None
    _,g=np.unique(g,return_inverse=True);Ng=np.bincount(g);ng=np.bincount(g[y],minlength=len(Ng))
    Kg=np.zeros((len(Ng),x.shape[1]),int);np.add.at(Kg,g,x)
    obs=gap(x[y].sum(0)==0,R,k);uni=gap(v47.miss(N,K,n),R,k)
    null=gap(null_fast(Ng,Kg,ng,rng,draws),R,k)
    return np.array([obs,uni,null,obs-uni,obs-null])
def thin(d,N,n,rng):
    assert 0<n<=len(d['yes']) and 0<=N-n<=len(d['no'])
    pos=rng.choice(d['yes'],n,replace=False);neg=rng.choice(d['no'],N-n,replace=False)
    ix=np.r_[pos,neg];y=np.r_[np.ones(n,bool),np.zeros(N-n,bool)]
    return d['x'][ix],d['g'][ix],y
def target(t,n,mode):
    if mode=='counts':return t['N'],t['n']
    return int(np.rint(t['N']/t['D']*n['D'])),int(np.rint(t['n']/t['roster']*n['roster']))
def feasible(d,N,n):return 2<=N and 1<=n<N and n<=len(d['yes']) and N-n<=len(d['no'])
def fixture():
    N=np.array([2,2,1,1]);n=np.array([2,0,1,0]);K=np.array([[2,1],[0,1],[1,0],[0,1]])
    a=null_fast(N,K,n,np.random.default_rng(42),512)
    b=v47.perm_null(N,K,n,42,512)[0]
    np.testing.assert_allclose(a,b,atol=1e-12)
    d=dict(x=np.arange(20).reshape(10,2),g=np.arange(10),yes=np.arange(4),no=np.arange(4,10))
    x,g,y=thin(d,5,2,np.random.default_rng(2));assert len(g)==5 and y.sum()==2 and len(set(g))==5 and (g[y]<4).all() and (g[~y]>=4).all()
    assert feasible(d,5,2) and not feasible(d,8,5)
    print('Exact genus-permutation and thinning fixtures passed.')
def interval(trop,north,actual,counts,sums,metric,seed):
    # Cluster multipliers, north reweighted within each target; equal tropical targets.
    rng=np.random.default_rng(seed);bounds=[]
    alln=np.flatnonzero(counts.sum(0)>0);counts=counts[:,alln];sums=sums[:,alln]
    north=[north[j] for j in alln]
    for key in ['block','source']:
        te,ti=np.unique([d[key] for d in trop],return_inverse=True)
        ne,ni=np.unique([d[key] for d in north],return_inverse=True)
        wT=rng.exponential(1,(BOOT,len(te)))[:,ti];wN=rng.exponential(1,(BOOT,len(ne)))[:,ni]
        nmean=(wN@sums.T)/(wN@counts.T)
        def mean(a):return (a*wT).sum(1)/wT.sum(1)
        bt=mean(actual[None,:]);bn=mean(nmean);bd=bt-bn
        bounds.append(np.quantile(np.stack([bt,bn,bd]),[.025,.975],axis=1))
    lo=np.min([b[0] for b in bounds],axis=0);hi=np.max([b[1] for b in bounds],axis=0)
    nmean=(sums.sum(1)/counts.sum(1)).mean();tmean=actual.mean()
    return [(m,l,h) for m,l,h in zip([tmean,nmean,tmean-nmean],lo,hi)]
def run(p,archive,out):
    assert os.environ.get('GITHUB_ACTIONS','').lower()!='true'
    with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==ARCHIVE
    ids,adj,rare,common,flor,focus,donors,gift,env,alt=pickle.load(open(p,'rb'))
    assert len(ids)==2234 and len(focus)==848
    cols=np.where(rare|common)[0];R=rare[cols];A=(adj-np.eye(100))[:,cols].astype(int)
    with zipfile.ZipFile(archive) as z:
        cr=pd.read_csv(z.open('fixed/canonical/input/chapter1_status_flora.csv.gz'),compression='gzip',usecols=['island_id','accepted_species'])
        mr=pd.read_csv(z.open('fixed/source/source/gift_native_mainland_flora.csv.gz'),compression='gzip',usecols=['entity_ID','work_species'])
    raw=mr.groupby('entity_ID').work_species.agg(set).to_dict();sizes=cr.groupby('island_id').accepted_species.nunique()
    north=[];trop=[]
    for i in focus:
        S=sorted(set().union(*(gift[j] for j in donors[i])));y=np.array([s in flor[i] for s in S]);g=pd.factorize([s.split()[0] for s in S])[0]
        d=dict(i=i,N=len(S),n=y.sum(),D=len(set().union(*(raw[j] for j in donors[i]))),roster=sizes[i],x=A[[ids[s] for s in S]],g=g,y=y,yes=np.flatnonzero(y),no=np.flatnonzero(~y),block=str(env.at[i,'spatial_block']),source=str(donors[i][0]))
        if env.at[i,'analysis_regime']=='tropical':
            vals=[endpoint(d['x'],g,y,R,np.random.default_rng(int.from_bytes(hashlib.sha256(f'{s}:{i}'.encode()).digest()[:8],'big')),512) for s in [202612251,202612252]]
            d['actual']=np.mean(vals,axis=0);trop.append(d)
        else:north.append(d)
    assert len(trop)==106 and len(north)==742
    np.testing.assert_allclose(np.mean([d['actual'][4] for d in trop]),4.477658877,atol=1e-6)
    res=[];diag=[];balance=[];names=['observed','species_null','genus_null','species_residual','genus_residual']
    for mode,seed in [('counts',52001),('relative_coverage',52002)]:
        rng=np.random.default_rng(seed);cnt=np.zeros((106,742),int);sums=np.zeros((5,106,742));bal=np.zeros((106,8));attempt=0
        for i,t in enumerate(trop):
            options=[(j,*target(t,d,mode)) for j,d in enumerate(north) if feasible(d,*target(t,d,mode))]
            if not options:continue
            for q in range(REPS):
                j,N,n=options[rng.integers(len(options))];d=north[j];attempt+=1
                x,g,y=thin(d,N,n,rng);v=endpoint(x,g,y,R,rng)
                if v is None:continue
                cnt[i,j]+=1;sums[:,i,j]+=v
                bal[i]+=np.array([t['N'],N,t['n'],n,t['N']/t['D'],N/d['D'],t['n']/t['roster'],n/d['roster']])
            if (i+1)%25==0:print(mode,i+1,'targets',flush=True)
        valid=cnt.sum(1)>=1
        good=cnt.sum(1)>=.9*REPS
        use=np.flatnonzero(valid);ns=np.flatnonzero(cnt[valid].sum(0)>0);tt=[trop[i] for i in use];nn=[north[j] for j in ns]
        assert len(use)>0
        tblocks=len(set(d['block'] for d in tt));tsources=len(set(d['source'] for d in tt));nblocks=len(set(d['block'] for d in nn));nsources=len(set(d['source'] for d in nn))
        gate=bool(good.mean()>=.85 and len(use)>=30 and min(tblocks,tsources,nblocks,nsources)>=10)
        diag.append(dict(mode=mode,targets_total=106,targets_valid=len(use),targets_90pct_valid=int(good.sum()),attempts=attempt,valid_draws=int(cnt.sum()),north_unique=len(ns),tropical_blocks=tblocks,tropical_sources=tsources,northern_blocks=nblocks,northern_sources=nsources,validity_gate=gate))
        b=(bal[valid]/cnt[valid].sum(1)[:,None]).mean(0)
        for k,m in enumerate(['N','n','donor_cov','shared_cov']):balance.append(dict(mode=mode,metric=m,tropical=b[2*k],thinned_north=b[2*k+1]))
        for k,name in enumerate(names):
            actual=np.array([trop[i]['actual'][k] for i in use]);C=cnt[valid];V=sums[k,valid]
            for arm,(est,lo,hi) in zip(['tropical','north_thinned','contrast'],interval(tt,north,actual,C,V,k,seed+100)):
                res.append(dict(mode=mode,metric=name,arm=arm,estimate=est,lower=lo,upper=hi))
        print(mode,'valid',len(use),'draws',cnt.sum(),flush=True)
    df=pd.DataFrame(res);dd=pd.DataFrame(diag);bb=pd.DataFrame(balance)
    c=df[(df.metric=='genus_residual')&(df.arm=='contrast')];n=df[(df.metric=='genus_residual')&(df.arm=='north_thinned')]
    if dd.validity_gate.all() and (c.estimate>=2).all() and (c.lower>0).all():decision='robust_to_random_depth'
    elif dd.validity_gate.all() and (c.lower>=-2).all() and (c.upper<=2).all() and (n.lower>0).all():decision='artifact_compatible'
    else:decision='inconclusive'
    df.to_csv(out/'RESULTS.csv',index=False);dd.to_csv(out/'DIAGNOSTICS.csv',index=False);bb.to_csv(out/'BALANCE.csv',index=False);(out/'DECISION.txt').write_text(decision+'\n')
    print(dd.to_string(index=False));print(bb.to_string(index=False));print(df[df.metric.str.endswith('residual')].to_string(index=False));print(decision)
if __name__=='__main__':
    fixture()
    a=argparse.ArgumentParser();a.add_argument('--private-pickle',type=Path);a.add_argument('--archive',type=Path);a.add_argument('--output',type=Path);args=a.parse_args()
    if args.private_pickle:run(args.private_pickle,args.archive,args.output)
