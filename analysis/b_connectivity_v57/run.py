"""Matched whole-genus deletion: Fabaceae versus equal-size non-Fabaceae sets."""
import argparse,hashlib,json,os,pickle,zipfile,importlib.util,itertools,math
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np,pandas as pd
p=Path(__file__).resolve().parents[1]/'b_connectivity_v55'/'run.py'
if not p.exists():p=Path(__file__).resolve().parents[2]/'v55/code/run.py'
spec=importlib.util.spec_from_file_location('v55',p);v55=importlib.util.module_from_spec(spec);spec.loader.exec_module(v55)
ARCHIVE=v55.ARCHIVE;REPS=v55.REPS
mask_of,vertices,graph_calculator,match_draws,bootstrap=v55.mask_of,v55.vertices,v55.graph_calculator,v55.match_draws,v55.bootstrap

def families(path):
    d=pd.DataFrame(json.loads(path.read_text()));fam=d[d.taxon_lvl.eq('family')].sort_values('lft')
    lut=defaultdict(set);left=fam.lft.to_numpy();right=fam.rgt.to_numpy();names=fam.taxon_name.to_numpy()
    for g,l,r in d[d.taxon_lvl.eq('genus')][['taxon_name','lft','rgt']].itertuples(index=False,name=None):
        z=np.flatnonzero((left<l)&(right>r))
        if len(z)==1:lut[g].add(names[z[0]])
        else:lut[g].add(None)
    return {g:next(iter(v)) for g,v in lut.items() if len(v)==1 and None not in v}
def groups(records):
    d=defaultdict(list)
    for g,f,p in records:d[(g,f)].append(p)
    return [(g,f,len(v),mask_of(v)) for (g,f),v in sorted(d.items())]
def deletion(gr,calc,rng):
    n=len(gr);target=[i for i,q in enumerate(gr) if q[1]=='Fabaceae']
    if not target:return 'no_fab',None
    candidate=[i for i,q in enumerate(gr) if q[1] not in ('Fabaceae','UNKNOWN')]
    def unite(ix):
        a=0
        for j in ix:a|=gr[j][3]
        return a
    allm=unite(range(n));target_set=set(target);tm=unite(target);rem=unite(i for i in range(n) if i not in target_set)
    if rem.bit_count()<2:return 'remaining_lt2',None
    g=len(target);s=sum(gr[j][2] for j in target);k=tm.bit_count();r=rem.bit_count()
    if len(candidate)<g:return 'control_lt3',None
    if math.comb(len(candidate),g)<=1024:sets=itertools.combinations(candidate,g)
    else:sets=sorted({tuple(sorted(rng.choice(candidate,g,replace=False))) for _ in range(512)})
    before=calc(allm);after=calc(rem);assert before is not None and after is not None
    val=lambda x:np.array([x[0]-before[0],before[1]-x[1]])
    controls=[]
    for q in sets:
        if sum(gr[j][2] for j in q)!=s:continue
        if unite(q).bit_count()!=k:continue
        qset=set(q);cm=unite(i for i in range(n) if i not in qset)
        if cm.bit_count()!=r:continue
        controls.append(val(calc(cm)))
    if len(controls)<3:return 'control_lt3',None
    fab=val(after);ctl=np.mean(controls,axis=0)
    return 'valid',np.r_[fab,ctl,fab-ctl,s,g,k,r,len(controls)]
def fixture():
    v55.fixture()
    # Every genus has one species, all same removal size, all four comparator genera available.
    calc=graph_calculator([['a','x'],['b','x'],['c','x'],['d','x'],['e','x']])
    gr=[('A','Fabaceae',1,1),('B','F1',1,2),('C','F2',1,4),('D','F3',1,8),('E','F4',1,16)]
    status,v=deletion(gr,calc,np.random.default_rng(1))
    assert status=='valid' and v[-1]==4 and v[6:10].tolist()==[1,1,1,4]
    np.testing.assert_allclose(v[:6],0)
    print('Whole-genus deletion exact match fixture passed.')

def run(p,archive,taxonomy,out):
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
    fm=families(taxonomy)
    nknown=sum(s.split()[0] in fm for s in ids)
    fab=[s for s in ids if fm.get(s.split()[0])=='Fabaceae']
    assert nknown==2225 and len(fab)==310 and len({s.split()[0] for s in fab})==97 and len({ids[s] for s in fab})==37
    rows=[];exposure=[];status_rows=[];matches=0;npairs=0
    names=['fab_iso','fab_giant','ctrl_iso','ctrl_giant','excess_iso','excess_giant','removed_species','removed_genera','removed_profiles','remaining_profiles','controls']
    for n,(i,a,b,q1,q2) in enumerate(eligible):
        rng=np.random.default_rng(int.from_bytes(hashlib.sha256(f'55001:{i}'.encode()).digest()[:8],'big'))
        ia=np.argpartition(rng.random((REPS,len(a))),29,axis=1)[:,:30]
        ib=np.argpartition(rng.random((REPS,len(b))),29,axis=1)[:,:30]
        ma=[mask_of(ids[a[j]] for j in ar) for ar in ia];mb=[mask_of(ids[b[j]] for j in ar) for ar in ib]
        ai,bi=match_draws([calc(m) for m in ma],[calc(m) for m in mb])
        if len(ai)<32:continue
        matches+=len(ai);npairs+=1
        rng2=np.random.default_rng(int.from_bytes(hashlib.sha256(f'57001:{i}'.encode()).digest()[:8],'big'))
        take=rng2.choice(len(ai),32,replace=False)
        data=[[(s.split()[0],fm.get(s.split()[0],'UNKNOWN'),ids[s]) for s in ar] for ar in [a,b]]
        for side,indices,which in [(0,ia,ai),(1,ib,bi)]:
            label='island' if side==0 else 'donor';valid=[];expo=[];sc=Counter()
            for h in take:
                gr=groups([data[side][j] for j in indices[which[h]]])
                assert sum(q[2] for q in gr)==30
                # Profile mass equally split across carrier genera (not species).
                carr=defaultdict(list)
                for _,family,_,mask in gr:
                    for j in vertices(mask):carr[j].append(family=='Fabaceae')
                expo.append([sum(q[2] for q in gr if q[1]=='Fabaceae')/30,sum(q[1]=='Fabaceae' for q in gr)/len(gr),np.mean([np.mean(v) for v in carr.values()])])
                status,v=deletion(gr,calc,rng2);sc[status]+=1
                if v is not None:valid.append(v)
            base=dict(side=label,block=str(north.at[i,'spatial_block']),source=str(donors[i][0]))
            exposure.append(dict(**base,**dict(zip(['species','genera','profile_mass'],np.mean(expo,axis=0)))))
            status_rows.append(dict(**base,**{k:sc[k] for k in ['no_fab','remaining_lt2','control_lt3','valid']}))
            if len(valid)>=8:rows.append(dict(**base,draws=len(valid),**dict(zip(names,np.mean(valid,axis=0)))))
        if (n+1)%50==0:print('islands',n+1,'valid arms',len(rows),flush=True)
    assert npairs==472 and matches==112902
    d=pd.DataFrame(rows);e=pd.DataFrame(exposure);st=pd.DataFrame(status_rows);support=[];res=[]
    for side in ['island','donor']:
        t=d[d.side.eq(side)];q=st[st.side.eq(side)]
        count=len(t);blocks=t.block.nunique();sources=t.source.nunique()
        support.append(dict(side=side,eligible_islands=472,islands=count,blocks=blocks,sources=sources,all_draws=32*472,**{k:int(q[k].sum()) for k in ['no_fab','remaining_lt2','control_lt3','valid']},retained_draws=int(t.draws.sum()),support=count>=100 and min(blocks,sources)>=20))
        if count:
            ci=bootstrap(t,names[:6],57002)
            for j,k in enumerate(names[:6]):res.append(dict(side=side,metric=k,estimate=100*t[k].mean(),lower=100*ci[j,0],upper=100*ci[j,1]))
            for k in names[6:]:res.append(dict(side=side,metric=k,estimate=t[k].mean(),lower=np.nan,upper=np.nan))
    s=pd.DataFrame(support);r=pd.DataFrame(res)
    s.to_csv(out/'SUPPORT.csv',index=False);r.to_csv(out/'RESULTS.csv',index=False)
    e=e.groupby('side')[['species','genera','profile_mass']].mean().reset_index()
    e.to_csv(out/'EXPOSURE.csv',index=False)
    gpath=Path(__file__).resolve().parents[1]/'b_connectivity_v56'/'results'/'GENERA.csv'
    if not gpath.exists():gpath=Path(__file__).resolve().parents[2]/'v56/code/results/GENERA.csv'
    gg=pd.read_csv(gpath);gg['family']=gg.genus.map(fm).fillna('UNKNOWN_OR_SUPPRESSED')
    agg=gg.groupby('family')[['plus_pp','minus_pp','net_pp']].sum().reset_index()
    agg.sort_values('net_pp',ascending=False).to_csv(out/'FAMILY_ATTRIBUTION.csv',index=False)
    decisions={}
    for side in ['island','donor']:
        q=r[r.side.eq(side)&r.metric.isin(['excess_iso','excess_giant'])]
        decisions[side]=bool(s.loc[s.side.eq(side),'support'].item() and len(q)==2 and (q.estimate>=2).all() and (q.lower>0).all())
    meta=dict(reference_species=2234,taxonomy_known=nknown,fab_species=len(fab),fab_genera=97,fab_profiles=37,matched_pairs=npairs,matched_draws=matches,taxonomy_sha256=hashlib.sha256(taxonomy.read_bytes()).hexdigest(),decisions=decisions,area_tested=False,tropical_tested=False)
    (out/'DECISION.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(s.to_string(index=False));print(r.to_string(index=False));print(e.to_string(index=False));print(agg.sort_values('net_pp',ascending=False).head(10).to_string(index=False));print(meta)
if __name__=='__main__':
    fixture()
    ap=argparse.ArgumentParser();ap.add_argument('--private-pickle',type=Path);ap.add_argument('--archive',type=Path);ap.add_argument('--taxonomy',type=Path);ap.add_argument('--output',type=Path);v=ap.parse_args()
    if v.private_pickle:run(v.private_pickle,v.archive,v.taxonomy,v.output)
