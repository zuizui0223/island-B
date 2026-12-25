"""Standalone matched-depth floral profile topology, no area or tropical outcomes."""
import argparse,hashlib,json,os,pickle,zipfile
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
import numpy as np,pandas as pd
from scipy.optimize import linear_sum_assignment
ARCHIVE='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
REPS=512; BOOT=1999
def mask_of(v):
    m=0
    for x in v:m|=1<<int(x)
    return m
def vertices(m):
    while m:
        l=m&-m;m^=l;yield l.bit_length()-1
def graph_calculator(profiles):
    profiles=np.asarray(profiles);a=((profiles[:,None,:]!=profiles[None,:,:]).sum(2)==1)
    adj=[mask_of(np.flatnonzero(r)) for r in a]
    levels=[[mask_of(np.flatnonzero(profiles[:,i]==v)) for v in np.unique(profiles[:,i])] for i in range(profiles.shape[1])]
    @lru_cache(maxsize=200000)
    def calc(m):
        k=m.bit_count()
        if k<2:return None
        isolated=sum(not (adj[j]&m) for j in vertices(m))
        rem=m;largest=0
        while rem:
            frontier=rem&-rem;seen=0
            while frontier:
                seen|=frontier;reach=0
                for j in vertices(frontier):reach|=adj[j]
                frontier=reach&m&~seen
            rem&=~seen;largest=max(largest,seen.bit_count())
        counts=[[int((m&s).bit_count()) for s in axis] for axis in levels]
        key=(k,*[sum(c>0 for c in axis) for axis in counts])
        spread=sum(k*k-sum(c*c for c in axis) for axis in counts)/(k*(k-1))
        return isolated/k,largest/k,key,spread
    return calc
def match_draws(a,b):
    by=[defaultdict(list),defaultdict(list)]
    for j,side in enumerate([a,b]):
        for i,v in enumerate(side):
            if v is not None:by[j][v[2]].append(i)
    ai=[];bi=[]
    for key,rows in by[0].items():
        cols=by[1].get(key,[])
        if not cols:continue
        dist=np.abs(np.array([a[i][3] for i in rows])[:,None]-np.array([b[j][3] for j in cols])[None,:])
        good=dist<=.05+1e-12;n=len(rows);m=len(cols)
        cost=np.c_[np.where(good,dist,1e6),np.full((n,n),1000.)]
        r,c=linear_sum_assignment(cost);ok=c<m
        assert good[r[ok],c[ok]].all()
        ai.extend(rows[i] for i in r[ok]);bi.extend(cols[j] for j in c[ok])
    return ai,bi
def fixture():
    # 0-1-2 path and isolated 3; one mismatch only.
    calc=graph_calculator([['a','x','u'],['b','x','u'],['b','y','u'],['c','z','v']])
    np.testing.assert_allclose(calc(15)[:2],[.25,.75]);np.testing.assert_allclose(calc(5)[:2],[1,.5]);assert calc(1) is None
    a=[(.1,.9,(3,2,2,1),1.1),(.5,.5,(3,2,2,1),1.2)]
    b=[(.2,.8,(3,2,2,1),1.11),(.1,.9,(3,2,2,1),1.8)]
    assert match_draws(a,b)==([0],[0])
    print('Induced graph and breadth/spread match fixtures passed.')
def bootstrap(d,cols,seed):
    rng=np.random.default_rng(seed);v=d[cols].to_numpy();bounds=[]
    for key in ['block','source']:
        _,idx=np.unique(d[key].astype(str),return_inverse=True);n=idx.max()+1
        if n<2:return np.full((len(cols),2),np.nan)
        # Aggregate cluster sums and counts, each sampled exponential weight is per cluster.
        sums=np.zeros((n,len(cols)));np.add.at(sums,idx,v);counts=np.bincount(idx)
        W=rng.exponential(1,(BOOT,n));s=(W@sums)/(W@counts)[:,None]
        bounds.append(np.quantile(s,[.0125,.9875],axis=0))
    return np.stack([np.min([a[0] for a in bounds],axis=0),np.max([a[1] for a in bounds],axis=0)],axis=1)
def sample_masks(s,rng):
    # Uniform sample via exchangeable random keys, exactly 30 distinct species.
    ix=np.argpartition(rng.random((REPS,len(s))),29,axis=1)[:,:30]
    return [mask_of(s[r]) for r in ix]
def average(a,b):
    x=np.asarray([v[:2] for v in a]);y=np.asarray([v[:2] for v in b]);z=(x-y)*np.array([1,-1])
    return dict(n=len(x),island_iso=x[:,0].mean(),donor_iso=y[:,0].mean(),island_giant=x[:,1].mean(),donor_giant=y[:,1].mean(),iso=z[:,0].mean(),giant=z[:,1].mean(),island_iso_zero=(x[:,0]==0).mean(),island_iso_one=(x[:,0]==1).mean(),donor_iso_zero=(y[:,0]==0).mean(),donor_iso_one=(y[:,0]==1).mean(),island_giant_zero=(x[:,1]==0).mean(),island_giant_one=(x[:,1]==1).mean(),donor_giant_zero=(y[:,1]==0).mean(),donor_giant_one=(y[:,1]==1).mean())
def run(p,archive,out):
    assert os.environ.get('GITHUB_ACTIONS','').lower()!='true'
    with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==ARCHIVE
    ids,adj,_,_,_,focus,donors,_,env,_=pickle.load(open(p,'rb'))
    with zipfile.ZipFile(archive) as z:
        def read(path,cols):return pd.read_csv(z.open(path),compression='gzip',usecols=cols)
        led=read('fixed/source/current/evidence/direct_only_trait_ledger.csv.gz',['accepted_species','trait_name','normalized_value','evidence_scope','evidence_quality'])
        flora=read('fixed/canonical/input/chapter1_status_flora.csv.gz',['island_id','accepted_species'])
        main=read('fixed/source/source/gift_native_mainland_flora.csv.gz',['entity_ID','work_species'])
    axes=['flower_primary_color','floral_form','floral_symmetry']
    t=led[led.trait_name.isin(axes)&led.evidence_scope.eq('species_direct')&led.evidence_quality.isin(['high','medium'])&led.normalized_value.notna()&~led.normalized_value.astype(str).str.contains('|',regex=False)]
    assert not t.duplicated(['accepted_species','trait_name']).any()
    wide=t.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=axes)[axes]
    assert len(wide)==2234 and set(wide.index)==set(ids)
    profiles=sorted(set(map(tuple,wide.to_numpy())));assert len(profiles)==100
    ix={p:i for i,p in enumerate(profiles)};assert all(ids[s]==ix[tuple(v)] for s,v in zip(wide.index,wide.to_numpy()))
    calc=graph_calculator(profiles)
    island=flora.groupby('island_id').accepted_species.agg(set).to_dict();main=main.groupby('entity_ID').work_species.agg(set).to_dict()
    north=env.loc[focus].query("analysis_regime=='northern_midlatitude'")
    assert len(north)==742
    known=set(ids);eligible=[]
    for i in sorted(north.index):
        I=island[i];D=set().union(*(main[j] for j in donors[i]));a=sorted(I&known);b=sorted(D&known)
        q1=len(a)/len(I);q2=len(b)/len(D)
        if min(len(a),len(b))>=30 and max(q1,q2)<=1.25*min(q1,q2)+1e-12:
            eligible.append((i,a,b,q1,q2))
    assert len(eligible)==491 and north.loc[[e[0] for e in eligible],'spatial_block'].nunique()==26 and len({donors[e[0]][0] for e in eligible})==31
    records=[];valid_n=0
    for n,(i,a,b,q1,q2) in enumerate(eligible):
        rng=np.random.default_rng(int.from_bytes(hashlib.sha256(f'55001:{i}'.encode()).digest()[:8],'big'))
        ma=sample_masks(np.array([ids[s] for s in a]),rng);mb=sample_masks(np.array([ids[s] for s in b]),rng)
        ca=[calc(m) for m in ma];cb=[calc(m) for m in mb]
        valid=[j for j in range(REPS) if ca[j] is not None and cb[j] is not None]
        base=dict(block=str(north.at[i,'spatial_block']),source=str(donors[i][0]),island=i)
        if len(valid)>=.9*REPS:
            valid_n+=1
            records.append(dict(**base,mode='species30',**average([ca[j] for j in valid],[cb[j] for j in valid])))
            # Equal occupied profile count within each valid paired species draw
            qa=[];qb=[]
            for j in valid:
                k=min(ma[j].bit_count(),mb[j].bit_count())
                def sub(m):return m if m.bit_count()==k else mask_of(rng.choice(list(vertices(m)),k,replace=False))
                qa.append(calc(sub(ma[j])));qb.append(calc(sub(mb[j])))
            records.append(dict(**base,mode='equal_k',**average(qa,qb)))
        ai,bi=match_draws(ca,cb)
        if len(ai)>=32:
            aa=[ca[j] for j in ai];bb=[cb[j] for j in bi]
            v=average(aa,bb)
            v['spread_delta']=np.abs(np.array([x[3] for x in aa])-np.array([x[3] for x in bb])).mean()
            v['spread_delta_max']=np.abs(np.array([x[3] for x in aa])-np.array([x[3] for x in bb])).max()
            records.append(dict(**base,mode='breadth_spread',**v))
        if (n+1)%50==0:print('islands',n+1,'matches',sum(r['mode']=='breadth_spread' for r in records),flush=True)
    df=pd.DataFrame(records);df=df.reindex(columns=df.columns.union(['spread_delta','spread_delta_max']));records_out=[];support=[]
    cols=['island_iso','donor_iso','island_giant','donor_giant','iso','giant']
    for mode in ['species30','equal_k','breadth_spread']:
        d=df[df['mode']==mode];nb=d.block.nunique();ns=d.source.nunique()
        supported=len(d)>=100 and min(nb,ns)>=20
        sat=all(max(d[f'{side}_{metric}_zero'].mean(),d[f'{side}_{metric}_one'].mean())>=.9 for side in ['island','donor'] for metric in ['iso','giant']) if len(d) else False
        support.append(dict(mode=mode,islands=len(d),blocks=nb,sources=ns,total_draws=int(d.n.sum()),median_draws=d.n.median(),support=supported,saturation=sat,mean_spread_delta=d.spread_delta.mean() if mode=='breadth_spread' else np.nan,max_spread_delta=d.spread_delta_max.max() if mode=='breadth_spread' else np.nan))
        if not len(d):continue
        ci=bootstrap(d,cols,55002)
        for j,col in enumerate(cols):records_out.append(dict(mode=mode,metric=col,estimate=100*d[col].mean(),lower=100*ci[j,0],upper=100*ci[j,1]))
    s=pd.DataFrame(support);r=pd.DataFrame(records_out)
    r.to_csv(out/'RESULTS.csv',index=False);s.to_csv(out/'SUPPORT.csv',index=False)
    a=r.query("mode=='species30' and metric in ['iso','giant']");b=r.query("mode=='equal_k' and metric in ['iso','giant']");c=r.query("mode=='breadth_spread' and metric in ['iso','giant']")
    valid_gate=valid_n>=.85*491
    primary_pass=valid_gate and (a.estimate>=2).all() and (a.lower>0).all() and (b.estimate>0).all() and (b.upper>0).all() and not bool(s.iloc[0].saturation)
    primary_equiv=valid_gate and (a.lower>=-2).all() and (a.upper<=2).all()
    conditional_pass=bool(s.iloc[2].support) and len(c)==2 and (c.estimate>=2).all() and (c.lower>0).all()
    decision=dict(eligible=491,valid_islands=valid_n,validity_gate=bool(valid_gate),primary_pass=bool(primary_pass),primary_equiv=bool(primary_equiv),conditional_pass=bool(conditional_pass),area_gate='failed_v54',tropical_tested=False,graph_outcomes_calculated=True)
    (out/'DECISION.json').write_text(json.dumps(decision,indent=2)+'\n')
    print(s.to_string(index=False));print(r.to_string(index=False));print(decision)
if __name__=='__main__':
    fixture()
    a=argparse.ArgumentParser();a.add_argument('--private-pickle',type=Path);a.add_argument('--archive',type=Path);a.add_argument('--output',type=Path);v=a.parse_args()
    if v.private_pickle:run(v.private_pickle,v.archive,v.output)
