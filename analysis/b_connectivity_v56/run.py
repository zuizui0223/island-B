"""Replay v55 matched draws and attribute local isolated-profile mass."""
import argparse,hashlib,json,os,pickle,zipfile,importlib.util
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
import numpy as np,pandas as pd
p=Path(__file__).resolve().parents[1]/'b_connectivity_v55'/'run.py'
if not p.exists():p=Path(__file__).resolve().parents[2]/'v55/code/run.py'
spec=importlib.util.spec_from_file_location('v55',p);v55=importlib.util.module_from_spec(spec);spec.loader.exec_module(v55)
ARCHIVE=v55.ARCHIVE;REPS=v55.REPS
mask_of,vertices,graph_calculator,match_draws,sample_masks,bootstrap=v55.mask_of,v55.vertices,v55.graph_calculator,v55.match_draws,v55.sample_masks,v55.bootstrap

def decomposition(m1,m2,adj):
    def isolated(m):return mask_of(j for j in vertices(m) if not (adj[j]&m))
    a,b=isolated(m1),isolated(m2)
    return a&m2&~b,b&m1&~a,a&~m2,b&~m1
def fixture():
    v55.fixture()
    adj=[2,5,2,0]
    a,b,c,d=decomposition(13,11,adj)
    # island 0,2,3 isolated; donor 0-1 connected and 3 isolated.
    assert (a,b,c,d)==(1,0,4,0)
    assert (a.bit_count()-b.bit_count()+c.bit_count()-d.bit_count())==2
    print('Shared/exclusive attribution fixture passed.')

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
    pr=np.asarray(profiles);dist=(pr[:,None,:]!=pr[None,:,:]).sum(2);adjmask=[mask_of(np.flatnonzero(r)) for r in dist==1]
    edgeaxis=np.argmax(pr[:,None,:]!=pr[None,:,:],axis=2)
    @lru_cache(maxsize=200000)
    def isolate(m):return mask_of(j for j in vertices(m) if not (adjmask[j]&m))
    @lru_cache(maxsize=100000)
    def event_parts(m1,m2):
        a,b=isolate(m1),isolate(m2)
        return a,b,a&m2&~b,b&m1&~a,a&~m2,b&~m1
    rows=[];profile_sum=np.zeros((100,6));genus_sum=defaultdict(lambda:np.zeros(2));genus_support=defaultdict(set)
    count_matches=0
    for n,(i,a,b,q1,q2) in enumerate(eligible):
        rng=np.random.default_rng(int.from_bytes(hashlib.sha256(f'55001:{i}'.encode()).digest()[:8],'big'))
        ma=sample_masks(np.array([ids[s] for s in a]),rng);mb=sample_masks(np.array([ids[s] for s in b]),rng)
        ca=[calc(m) for m in ma];cb=[calc(m) for m in mb]
        ai,bi=match_draws(ca,cb)
        if len(ai)<32:continue
        count_matches+=len(ai)
        full=[mask_of(ids[s] for s in a),mask_of(ids[s] for s in b)]
        gs=[set(s.split()[0] for s in ar) for ar in [a,b]]
        by=[]
        for ar in [a,b]:
            d=defaultdict(set)
            for s in ar:d[ids[s]].add(s.split()[0])
            by.append({p:tuple(sorted(g)) for p,g in d.items()})
        vals=defaultdict(float);pc=np.zeros((100,6));local_genus=defaultdict(lambda:np.zeros(2))
        for j,l in zip(ai,bi):
            m1,m2=ma[j],mb[l];k=m1.bit_count();assert k==m2.bit_count()
            ia,ib,sp,sn,ep,en=event_parts(m1,m2);w=1/k
            for side,m,im in [(0,m1,ia),(1,m2,ib)]:
                p=list(vertices(m));iso=list(vertices(im));pc[p,side]+=1
                pc[iso,side+2]+=1
                pc[iso,side+4]+=w
            for label,m in [('shared_plus',sp),('shared_minus',sn),('exclusive_plus',ep),('exclusive_minus',en)]:
                vals[label]+=m.bit_count()*w
            for side,centers,win in [(0,sp,m2),(1,sn,m1)]:
                sign='plus' if side==0 else 'minus';other=1-side
                for center in vertices(centers):
                    state='draw_only' if adjmask[center]&full[side] else 'recorded_absence'
                    vals[state+'_'+sign]+=w
                    ns=list(vertices(adjmask[center]&win));assert ns
                    step=w/len(ns)
                    for v in ns:
                        vals['axis_'+axes[edgeaxis[center,v]]+'_'+sign]+=step
                        if (1<<v)&full[side]:
                            vals['neighbor_profile_present_'+sign]+=step
                        else:
                            genera=by[other][v];assert genera
                            portion=step/len(genera)
                            for g in genera:
                                status='genus_present' if g in gs[side] else 'genus_absent'
                                vals[status+'_'+sign]+=portion
                                local_genus[g][side]+=portion
        keys=['shared','exclusive','draw_only','recorded_absence',*['axis_'+x for x in axes],'neighbor_profile_present','genus_present','genus_absent']
        row=dict(block=str(north.at[i,'spatial_block']),source=str(donors[i][0]),draws=len(ai))
        for key in keys:
            for sign in ['plus','minus']:row[key+'_'+sign]=vals[key+'_'+sign]/len(ai)
            row[key+'_net']=row[key+'_plus']-row[key+'_minus']
        row['total_net']=row['shared_net']+row['exclusive_net']
        # Exact mass identities at island level
        np.testing.assert_allclose(row['shared_net'],row['draw_only_net']+row['recorded_absence_net'],atol=1e-10)
        np.testing.assert_allclose(row['shared_net'],sum(row['axis_'+x+'_net'] for x in axes),atol=1e-10)
        np.testing.assert_allclose(row['shared_net'],sum(row[s+'_net'] for s in ['neighbor_profile_present','genus_present','genus_absent']),atol=1e-10)
        np.testing.assert_allclose(row['total_net'],(pc[:,4]-pc[:,5]).sum()/len(ai),atol=1e-10)
        rows.append(row);profile_sum+=pc/len(ai)
        for g,w in local_genus.items():
            genus_sum[g]+=w/len(ai);genus_support[g].add(n)
        if (n+1)%50==0:print('islands',n+1,'retained',len(rows),flush=True)
    d=pd.DataFrame(rows);assert len(d)==472 and count_matches==112902
    assert d.block.nunique()==23 and d.source.nunique()==29
    refvalue=1.116161
    np.testing.assert_allclose(100*d.total_net.mean(),refvalue,atol=1e-6)
    cols=[c for c in d.columns if c.endswith(('_net','_plus','_minus'))]
    ci=bootstrap(d,cols,56001)
    r=pd.DataFrame(dict(metric=cols,estimate=100*d[cols].mean().to_numpy(),lower=100*ci[:,0],upper=100*ci[:,1]))
    r.to_csv(out/'ATTRIBUTION.csv',index=False)
    s=profile_sum/len(d)
    counts=np.bincount(list(ids.values()),minlength=100)
    prof=pd.DataFrame(profiles,columns=axes);prof['profile_id']=np.arange(100);prof['global_degree']=(dist==1).sum(1);prof['global_carriers']=counts
    prof['island_occupancy']=s[:,0];prof['donor_occupancy']=s[:,1];prof['island_isolation_conditional']=np.divide(s[:,2],s[:,0],out=np.full(100,np.nan),where=s[:,0]>0);prof['donor_isolation_conditional']=np.divide(s[:,3],s[:,1],out=np.full(100,np.nan),where=s[:,1]>0)
    prof['island_isolate_pp']=100*s[:,4];prof['donor_isolate_pp']=100*s[:,5];prof['net_pp']=100*(s[:,4]-s[:,5]);prof.sort_values('net_pp',ascending=False).to_csv(out/'PROFILES.csv',index=False)
    genera=[];hidden=np.zeros(2)
    for g,w in genus_sum.items():
        if len(genus_support[g])>=10:genera.append(dict(genus=g,islands=len(genus_support[g]),plus_pp=100*w[0]/len(d),minus_pp=100*w[1]/len(d),net_pp=100*(w[0]-w[1])/len(d)))
        else:hidden+=w
    genera.append(dict(genus='OTHER_SUPPRESSED',islands=np.nan,plus_pp=100*hidden[0]/len(d),minus_pp=100*hidden[1]/len(d),net_pp=100*(hidden[0]-hidden[1])/len(d)))
    gd=pd.DataFrame(genera).sort_values('net_pp',ascending=False);gd.to_csv(out/'GENERA.csv',index=False)
    (out/'SUPPORT.json').write_text(json.dumps(dict(islands=len(d),blocks=d.block.nunique(),sources=d.source.nunique(),matches=count_matches,reference_isolation_pp=refvalue,area_tested=False,tropical_tested=False),indent=2)+'\n')
    print(r.to_string(index=False));print(prof.sort_values('net_pp',ascending=False).head(10).to_string(index=False));print(gd.head(10).to_string(index=False))
if __name__=='__main__':
    fixture()
    a=argparse.ArgumentParser();a.add_argument('--private-pickle',type=Path);a.add_argument('--archive',type=Path);a.add_argument('--output',type=Path);v=a.parse_args()
    if v.private_pickle:run(v.private_pickle,v.archive,v.output)
