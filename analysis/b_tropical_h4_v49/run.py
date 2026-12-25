"""v49 exploratory H4a. Private biological data never enter CI."""
import argparse, hashlib, itertools, os, pickle, zipfile, importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.metrics import log_loss,brier_score_loss

path=Path(__file__).resolve().parents[1]/'b_genus_structure_v47'/'run.py'
if not path.exists(): path=Path(__file__).resolve().parents[2]/'v47/code/run.py'
spec=importlib.util.spec_from_file_location('v47',path)
v47=importlib.util.module_from_spec(spec);spec.loader.exec_module(v47)
ARCHIVE='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'

def subset(logw,k,draws,rng):
    """Exactly sample fixed-size subset with probability proportional to product of odds."""
    m=len(logw)
    if k==0:return np.zeros((draws,m),bool)
    if k==m:return np.ones((draws,m),bool)
    z=np.full((m+1,k+1),-np.inf);z[:,0]=0
    for j in range(m-1,-1,-1):
        z[j,1:]=np.logaddexp(z[j+1,1:],logw[j]+z[j+1,:-1])
    rem=np.full(draws,k);out=np.zeros((draws,m),bool)
    for j in range(m):
        ok=rem>0
        pr=np.zeros(draws)
        pr[ok]=np.exp(logw[j]+z[j+1,rem[ok]-1]-z[j,rem[ok]])
        out[:,j]=rng.random(draws)<pr
        rem-=out[:,j]
    assert not rem.any()
    return out

def weighted(N,K,n,logw,R,keep,seed,draws=512):
    rng=np.random.default_rng(seed);total=np.ones((draws,K.shape[1]));mov=np.zeros(len(N),bool)
    for c in np.unique(N):
        ix=np.flatnonzero(N==c); a=n[ix]; b=K[ix]
        if len(set(a))==1:
            total*=v47.miss(c,b,a[:,None]).prod(0);continue
        mov[ix]=True
        pos=a[a>0];z=subset(logw[ix],len(pos),draws,rng)
        p=np.zeros(z.shape,int)
        if len(pos):
            p[z]=pos[np.argsort(rng.random((draws,len(pos))),axis=1)].ravel()
        assert np.all(p.sum(1)==a.sum()) and np.all((p>0).sum(1)==len(pos))
        for j in range(len(ix)):total*=v47.miss(c,b[j][None,:],p[:,j,None])
    gaps=100*(total[:,keep&R].mean(1)-total[:,keep&~R].mean(1))
    return gaps.mean(),gaps.std(ddof=1)/np.sqrt(draws),((n>0)&mov).sum()/(n>0).sum(),n[mov].sum()/n.sum()

def fixture():
    v47.fixture()
    rng=np.random.default_rng(13); w=np.array([1.,2.,4.,8.]); k=2
    a=subset(np.log(w),k,40000,rng)
    combos=list(itertools.combinations(range(4),k));pr=np.array([w[list(c)].prod() for c in combos]);pr/=pr.sum()
    empirical=[np.mean(a[:,c].all(1)) for c in combos]
    np.testing.assert_allclose(empirical,pr,atol=.009,rtol=0)
    N=np.array([2,2,1,1]); n=np.array([2,0,1,0]);K=np.array([[2,1],[0,1],[1,0],[0,1]])
    logw=np.log(w);R=np.array([True,False]);keep=np.ones(2,bool)
    vals=[];weights=[]
    for a,b in [(2,0),(0,2)]:
        for c,d in [(1,0),(0,1)]:
            u=np.array([a,b,c,d]);z=v47.miss(N[:,None],K,u[:,None]).prod(0)
            vals.append(100*(z[0]-z[1]));weights.append(w[u>0].prod())
    got=weighted(N,K,n,logw,R,keep,42,50000)
    assert abs(got[0]-np.average(vals,weights=weights))<1 and got[2:]==(1,1)
    print('Exact weighted subset and analytic zero-hit fixtures passed.')

def audit(cr,ids,focus,env,donors,independent):
    # Input only after source, island geometry, taxonomic scope and independence have been reviewed.
    native=cr[cr.origin_status.eq('native')].groupby('island_id').accepted_species.agg(set).to_dict()
    result=[]
    if independent:
        q=pd.read_csv(independent)
        required={'island_id','accepted_species','source','independence_verified','island_scope_verified','native_scope_verified'}
        assert required<=set(q) and q[list(required)].notna().all().all()
        q=q[q.independence_verified.eq(True)&q.island_scope_verified.eq(True)&q.native_scope_verified.eq(True)]
        for i,d in q.groupby('island_id'):
            if i not in focus:continue
            s=set(d.accepted_species);t=native.get(i,set())
            if not s:continue
            result.append(dict(island=i,region=env.at[i,'analysis_regime'],block=env.at[i,'spatial_block'],source=donors[i][0],recall=len(s&t)/len(s),jaccard=len(s&t)/len(s|t),trait_cover=len(s&ids.keys())/len(s)))
    d=pd.DataFrame(result,columns=['island','region','block','source','recall','jaccard','trait_cover'])
    a=[]
    for reg in ['tropical','northern_midlatitude']:
        t=d[d.region.eq(reg)]
        a.append(dict(region=reg,islands=len(t),blocks=t.block.nunique(),sources=t.source.nunique(),recall=t.recall.median(),jaccard=t.jaccard.median(),trait_cover=t.trait_cover.median(),gate='eligible_for_review' if len(t)>=30 and t.block.nunique()>=10 and t.source.nunique()>=10 else 'not_met'))
    return d,pd.DataFrame(a)

def run(p,archive,out,independent):
    assert os.environ.get('GITHUB_ACTIONS','').lower()!='true'
    with archive.open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==ARCHIVE
    ids,adj,rare,common,flor,focus,donors,gift,env,alt=pickle.load(open(p,'rb'))
    assert len(focus)==848 and len(ids)==2234
    with zipfile.ZipFile(archive) as z:
        def read(f,cols):return pd.read_csv(z.open(f),compression='gzip',usecols=cols)
        cr=read('fixed/canonical/input/chapter1_status_flora.csv.gz',['island_id','accepted_species','origin_status','status_resolved'])
        mr=read('fixed/source/source/gift_native_mainland_flora.csv.gz',['entity_ID','work_species'])
    raw=mr.groupby('entity_ID').work_species.agg(set).to_dict()
    reg_gen={k:{s.split()[0] for s in v} for k,v in raw.items()}
    from collections import Counter
    prev=Counter(g for gs in reg_gen.values() for g in gs)
    sizes=cr.groupby('island_id').accepted_species.nunique();res=cr.groupby('island_id').status_resolved.mean()
    audited,summary=audit(cr,ids,focus,env,donors,independent);summary.to_csv(out/'AUDIT.csv',index=False)
    cols=np.where(rare|common)[0];R=rare[cols];A=(adj-np.eye(100))[:,cols].astype(int)
    rows=[];items={}
    for i in focus:
        S=sorted(set().union(*(gift.get(j,set()) for j in donors[i])));T=flor[i]
        y=np.array([s in T for s in S]);g,gn=pd.factorize(np.array([s.split()[0] for s in S]))
        Ng=np.bincount(g);ng=np.bincount(g[y],minlength=len(Ng))
        x=A[[ids[s] for s in S]];K=x.sum(0);keep=K>0
        Kg=np.zeros((len(Ng),x.shape[1]),int);np.add.at(Kg,g,x)
        obs=(x[y].sum(0)==0).astype(float)
        def gap(q):return 100*(q[keep&R].mean()-q[keep&~R].mean())
        all_cand=set().union(*(raw[j] for j in donors[i]));raw_n=Counter(s.split()[0] for s in all_cand)
        # Raw checklist prevalence excluding all five focal donor entities.
        preval=[(prev[h]-sum(h in reg_gen[j] for j in donors[i]))/(len(raw)-5) for h in gn]
        assert min(preval)>=0 and max(preval)<=1
        base=dict(island=i,region=env.at[i,'analysis_regime'],block=env.at[i,'spatial_block'],source=donors[i][0],
                  trait_cover=len(T)/sizes[i],origin_cover=res[i],donor_cover=len(S)/len(all_cand),roster=np.log(sizes[i]))
        for k in ['log_island_area_km2','log_distance_to_continent_km','climate_pc1','climate_pc2','climate_pc3','climate_pc4']:base[k]=env.at[i,k]
        for j,h in enumerate(gn):rows.append(dict(**base,genus_index=j,y=int(ng[j]>0),candidate=np.log(Ng[j]),raw_candidate=np.log(raw_n[h]),prevalence=np.log1p(preval[j]*(len(raw)-5))))
        seed=lambda x:int.from_bytes(hashlib.sha256(f'{x}:{i}'.encode()).digest()[:8],'big')
        z=[v47.perm_null(Ng,Kg,ng,seed(s))[0] for s in [202612251,202612252]]
        items[i]=(Ng,Kg,ng,R,keep,gap(obs),gap(np.mean(z,axis=0)),seed(202612253))
    df=pd.DataFrame(rows);assert df[['island','region','block','source','y','prevalence']].notna().all().all()
    features=['candidate','raw_candidate','trait_cover','origin_cover','donor_cover','roster','log_island_area_km2','log_distance_to_continent_km','climate_pc1','climate_pc2','climate_pc3','climate_pc4']
    scores=[]; results=[]
    for reg,d in df.groupby('region'):
        d=d.reset_index(drop=True)
        for group in ['block','source']:
            pred=np.zeros((len(d),2));coef=[]
            for tr,te in GroupKFold(n_splits=5).split(d,groups=d[group]):
                assert not set(d[group].iloc[tr])&set(d[group].iloc[te])
                for j,fs in enumerate([features,features+['prevalence']]):
                    model=make_pipeline(SimpleImputer(strategy='median', add_indicator=True),StandardScaler(),LogisticRegression(C=1,max_iter=500))
                    model.fit(d[fs].iloc[tr],d.y.iloc[tr]);pred[te,j]=model.decision_function(d[fs].iloc[te])
                    if j:coef.append(model[-1].coef_[0,len(fs)-1])
            prob=expit(pred)
            for j,name in enumerate(['baseline','prevalence']):
                cal=LogisticRegression(C=1e6).fit(pred[:,j,None],d.y)
                scores.append(dict(region=reg,holdout=group,model=name,n=len(d),islands=d.island.nunique(),log_loss=log_loss(d.y,prob[:,j]),brier=brier_score_loss(d.y,prob[:,j]),observed=d.y.mean(),predicted=prob[:,j].mean(),cal_intercept=cal.intercept_[0],cal_slope=cal.coef_[0,0],prevalence_coef_mean=np.mean(coef) if j else np.nan))
            for i,ix in d.groupby('island').indices.items():
                Ng,Kg,ng,R,keep,obs,uni,seed=items[i]
                ii=np.asarray(ix);assert np.array_equal(d.genus_index.iloc[ii],np.arange(len(Ng)))
                b=weighted(Ng,Kg,ng,pred[ii,0],R,keep,seed)
                a=weighted(Ng,Kg,ng,pred[ii,1],R,keep,seed+1)
                results.append(dict(island=i,region=reg,holdout=group,block=d.block.iloc[ii[0]],source=d.source.iloc[ii[0]],observed=obs,uniform=uni,baseline=b[0],prevalence=a[0],uniform_residual=obs-uni,baseline_residual=obs-b[0],residual=obs-a[0],increment=a[0]-uni,prevalence_increment=a[0]-b[0],mcse=a[1],movable_genus=a[2],movable_species=a[3]))
            print(reg,group,'done',flush=True)
    s=pd.DataFrame(scores);s.to_csv(out/'PREDICTION.csv',index=False)
    r=pd.DataFrame(results);agg=[]
    for (reg,group),d in r.groupby(['region','holdout']):
        for label,t in [('original',d),('independent',d[d.island.isin(audited.island)])]:
            if len(t)<2:continue
            for m in ['observed','uniform','baseline','prevalence','uniform_residual','baseline_residual','residual','increment','prevalence_increment','mcse','movable_genus','movable_species']:
                v=v47.fit(t[m],np.ones((len(t),1)),[t.block,t.source],0)
                if v:agg.append([reg,group,label,m,*v])
    a=pd.DataFrame(agg,columns='region holdout subset metric islands blocks sources estimate lower upper'.split());a.to_csv(out/'RESULTS.csv',index=False)
    print(s.to_string(index=False));print(a[a.metric.isin(['uniform_residual','baseline_residual','residual','increment','prevalence_increment','mcse'])].to_string(index=False))

if __name__=='__main__':
    fixture()
    a=argparse.ArgumentParser();a.add_argument('--private-pickle',type=Path);a.add_argument('--archive',type=Path);a.add_argument('--output',type=Path);a.add_argument('--independent-native',type=Path);args=a.parse_args()
    if args.private_pickle:run(args.private_pickle,args.archive,args.output,args.independent_native)
