#!/usr/bin/env python3
"""Owner-local origin-blind broad endpoint replay and identifier-free cluster replay.
Cluster vectors remain private pending review; omission of IDs is not a release licence.
No native-status analysis, new labels, or independent biological replication.
"""
import argparse, collections, hashlib, itertools, json, math, os, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ARCHIVE='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
BASE_ZIP='4f3d7f8bd0555b631bb854c0865193fd4891227929d78eafa46224aabfd4ea2f'
BASE_JSON='9cc4ef3bb751f4f8b6c918e8840602fa13f80aa019dd280e443174196aed163e'
INPUTS={
 'fixed/source/current/evidence/direct_only_trait_ledger.csv.gz':('9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745',['accepted_species','trait_name','normalized_value','evidence_scope','evidence_quality']),
 'fixed/canonical/input/chapter1_status_flora.csv.gz':('6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a',['island_id','accepted_species']),
 'fixed/isolation/results/purpose_shortest_island_data.csv':('9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a',['island_id','analysis_regime','spatial_block']),
 'fixed/source/result/island_source_assignments.csv.gz':('8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44',['island_id','source_mode','source_rank','entity_ID']),
 'fixed/source/source/gift_native_mainland_flora.csv.gz':('3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef',['entity_ID','work_species'])}
TRAITS=['flower_primary_color','floral_form','floral_symmetry'];N=15;DRAWS=1000;SEEDS=(20261206,20261207);BOOT=1999
METRICS=('rare','common','raw_gap','adjusted_gap','adjusted_seed1','adjusted_seed2')
REGIONS=('northern_high_latitude','northern_midlatitude','southern_extratropical','tropical')
RAW_TOL=1e-10;ADJ_TOL=1e-6 # previously documented post-diagnosis equivalence, not exact replay

def sha(b):return hashlib.sha256(b).hexdigest()
def dig(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def seed(*a):return int.from_bytes(hashlib.sha256(':'.join(map(str,a)).encode()).digest()[:8],'big')
def write(p,x):
    assert not p.exists()
    with p.open('x') as f:json.dump(x,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
def baseline(p):
    assert dig(p)==BASE_ZIP
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None and z.namelist()==['anonymous_rarity_geometry.json']
        b=z.read(z.namelist()[0]);assert sha(b)==BASE_JSON
    x=json.loads(b);assert x['seeds']==list(SEEDS) and x['numerical_draws_per_seed']==DRAWS
    return {v['region']:v for v in x['panels'] if v['scope']=='all_recorded' and v['n']==N}
def genus(s):
    w=str(s).strip().split();return w[0] if len(w)>=2 and w[0][0].isalpha() else ''
def groups(names):
    d=collections.defaultdict(list)
    for s in sorted(names):
        if genus(s):d[genus(s)].append(s)
    return [d[g] for g in sorted(d)]
def expected(q,n):
    dp=np.zeros((n+1,q.shape[1]));dp[0]=1.
    for m,row in enumerate(q,1):
        j=np.arange(1,min(n,m)+1)[:,None]/m
        dp[1:len(j)+1]=(1-j)*dp[1:len(j)+1]+j*row*dp[:len(j)]
    return np.clip(1-dp[n],0.,1.)
def fixture():
    q=np.random.default_rng(13).random((7,4))
    for n in range(1,8):
        ex=1-np.mean([np.prod(q[list(k)],axis=0) for k in itertools.combinations(range(7),n)],axis=0)
        np.testing.assert_allclose(expected(q,n),ex,rtol=0,atol=1e-14)
def summary(a,region,metric,cl):
    a=np.asarray(a,float);assert a.ndim==1 and np.isfinite(a).all() and len(a)>=5
    rng=np.random.default_rng(seed(20261206,region,'all_recorded',N,'genera_r1_delta_'+metric,cl))
    v=a[rng.integers(len(a),size=(BOOT,len(a)))].mean(axis=1)
    return [float(a.mean()),*np.quantile(v,[.025,.975]).tolist()]
def stage(archive,old):
    fixture();assert dig(archive)==ARCHIVE
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert all(sha(z.read(p))==h for p,(h,_) in INPUTS.items())
        def read(p):
            cols=INPUTS[p][1];f=pd.read_csv(z.open(p),compression='gzip' if p.endswith('.gz') else None,usecols=cols)
            assert set(f.columns)==set(cols);return f
        ledger,flora,geo,src,mainland=[read(p) for p in INPUTS]
    # The island input is strictly only the two incidence columns. The full
    # compressed-file digest authenticates provenance, not use of origin labels.
    assert set(flora.columns)=={'island_id','accepted_species'}
    t=ledger[ledger.trait_name.isin(TRAITS)&ledger.evidence_scope.eq('species_direct')&ledger.evidence_quality.isin(['high','medium'])&ledger.normalized_value.notna()&~ledger.normalized_value.astype(str).str.contains('|',regex=False)]
    assert not t.duplicated(['accepted_species','trait_name']).any()
    d=t.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=TRAITS)[TRAITS];assert len(d)==2234
    profiles=sorted(set(map(tuple,d.to_numpy())));assert len(profiles)==100
    idx={p:i for i,p in enumerate(profiles)};ids={str(s):idx[tuple(row)] for s,row in zip(d.index,d.to_numpy())}
    g=[set() for _ in profiles]
    for s,k in ids.items():g[k].add(genus(s))
    counts=np.array(list(map(len,g)));rare=counts<=2;common=counts>=26
    assert (int(rare.sum()),int(common.sum()))==(37,11)
    a=np.array(profiles);adj=((a[:,None,:]!=a[None,:,:]).sum(axis=2)<=1).astype(float)
    null=[0.]
    for k in range(1,16):
        cov=np.array([1-math.comb(100-int(deg),k)/math.comb(100,k) for deg in adj.sum(axis=0)])
        null.append(float(cov[rare].mean()-cov[common].mean()))
    null=np.array(null)
    f=flora[flora.accepted_species.isin(d.index)].copy();assert not f.isna().any().any() and not f.duplicated(['island_id','accepted_species']).any()
    sizes=f.groupby('island_id').accepted_species.nunique();eligible=set(sizes[sizes>=30].index);f=f[f.island_id.isin(eligible)]
    assert len(eligible)==928 and len(f)==81635
    geo=geo.drop_duplicates();assert not geo.island_id.duplicated().any() and eligible<=set(geo.island_id);loc=geo.set_index('island_id')
    src=src[src.island_id.isin(eligible)&src.source_mode.eq('geo_k5')&src.source_rank.between(1,5)];assert not src.duplicated(['island_id','source_rank']).any()
    donors=src.sort_values(['island_id','source_rank']).groupby('island_id').entity_ID.agg(tuple).to_dict();assert all(len(donors[i])==len(set(donors[i]))==5 for i in eligible)
    gift=mainland[mainland.work_species.isin(d.index)].groupby('entity_ID').work_species.agg(set).to_dict()
    def score(groups,i,side):
        v=[np.array([ids[x] for x in ss],int) for ss in groups]
        lengths=np.array(list(map(len,v)));offsets=np.r_[0,np.cumsum(lengths)[:-1]];flat=np.concatenate(v)
        freq=np.stack([np.bincount(x,minlength=100)/len(x) for x in v]);q=np.clip(1-freq@adj,0,1)
        cov=expected(q,N);ra=float(cov[rare].mean());co=float(cov[common].mean());raw=ra-co
        ad=[]
        for sd in SEEDS:
            rng=np.random.default_rng(seed(sd,i,'all_recorded',side,N));gg=np.argpartition(rng.random((DRAWS,len(lengths))),N-1,axis=1)[:,:N]
            sample=offsets[gg]+(rng.random(gg.shape)*lengths[gg]).astype(int);p=np.sort(flat[sample],axis=1)
            k=1+(p[:,1:]!=p[:,:-1]).sum(axis=1);ad.append(raw-float(null[k].mean()))
        return np.array([ra,co,raw,float(np.mean(ad)),*ad])
    data=[]
    for i,x in f.groupby('island_id'):
        names=set(x.accepted_species);donor=set().union(*(gift.get(j,set()) for j in donors[i]))-names
        left,right=groups(names),groups(donor)
        if min(len(left),len(right))<N:continue
        row={'region':str(loc.at[i,'analysis_regime']),'block':str(loc.at[i,'spatial_block']),'source':donors[i][0]}
        if row['region']!='northern_high_latitude':
            v=score(left,i,'local')-score(right,i,'donor');row.update(dict(zip(METRICS,v)))
            assert abs(v[0]-v[1]-v[2])<1e-12
        data.append(row)
    df=pd.DataFrame(data);assert len(df)==927
    out={'schema_version':1,'scope':'all_recorded','n_genera':N,'reference_species':2234,'reference_profiles':100,'genus_rare_profiles':37,'genus_common_profiles':11,'eligible_islands':928,'matched_pairs':927,'archive_sha256':ARCHIVE,'prior_geometry_json_sha256':BASE_JSON,'island_incidence_columns':['island_id','accepted_species'],'input_member_columns':{p:cols for p,(_,cols) in INPUTS.items()},'origin_labels_used':False,'mainland_native_roster_still_required':True,'cluster_vectors_author_only':True,'rights_cleared':False,'panels':{}}
    for region in REGIONS:
        r=df[df.region==region];support={'islands':len(r),'blocks':r.block.nunique(),'sources':r.source.nunique()}
        p=old[region];assert support==p['support']
        item={'support':support,'estimable':p['estimable'],'cluster_means':{}}
        if p['estimable']:
            for cl in ('block','source'):
                # Preserve original sort order but remove actual group IDs.
                item['cluster_means'][cl]={m:r.groupby(cl,sort=True)[m].mean().to_numpy(float).tolist() for m in METRICS}
        out['panels'][region]=item
    return out

def verify(capsule,old):
    assert capsule['schema_version']==1 and capsule['scope']=='all_recorded' and capsule['n_genera']==15
    assert capsule['origin_labels_used'] is False and capsule['mainland_native_roster_still_required'] is True
    assert capsule['archive_sha256']==ARCHIVE and capsule['prior_geometry_json_sha256']==BASE_JSON
    assert capsule['matched_pairs']==927 and capsule['eligible_islands']==928 and capsule['cluster_vectors_author_only'] and not capsule['rights_cleared']
    assert capsule['island_incidence_columns']==['island_id','accepted_species'] and capsule['input_member_columns']=={p:cols for p,(_,cols) in INPUTS.items()}
    assert set(capsule['panels'])==set(REGIONS)
    errors={'raw':[],'adjusted':[]};results={};vectors=0;values=0
    for reg in REGIONS:
        p=old[reg];q=capsule['panels'][reg];assert q['support']==p['support'] and q['estimable']==p['estimable']
        r={'support':q['support'],'estimable':q['estimable'],'estimates':{}}
        if not q['estimable']:
            assert not q['cluster_means'];results[reg]=r;continue
        d=next(x for x in p['definitions'] if x['rarity']=='genera' and x['radius']==1)
        assert set(q['cluster_means'])=={'block','source'}
        for cl,v in q['cluster_means'].items():
            assert set(v)==set(METRICS);n=q['support']['blocks' if cl=='block' else 'sources'];assert all(len(a)==n for a in v.values())
            np.testing.assert_allclose(np.array(v['rare'])-v['common'],v['raw_gap'],rtol=0,atol=1e-12)
            np.testing.assert_allclose((np.array(v['adjusted_seed1'])+v['adjusted_seed2'])/2,v['adjusted_gap'],rtol=0,atol=1e-12)
            for m in METRICS:
                vals=v[m];vectors+=1;values+=len(vals);s=summary(vals,reg,m,cl);old_s=d['estimates']['delta_'+m][cl];target=[old_s['estimate'],*old_s['interval']];e=float(np.max(np.abs(np.array(s)-target)))
                tag='adjusted' if m.startswith('adjusted') else 'raw';errors[tag].append(e)
                r['estimates'].setdefault(m,{})[cl]=s
        results[reg]=r
    assert len(errors['raw'])==len(errors['adjusted'])==18
    assert max(errors['raw'])<=RAW_TOL and max(errors['adjusted'])<=ADJ_TOL,(max(errors['raw']),max(errors['adjusted']))
    return {'status':'origin_blind_broad_endpoint_cluster_replay','source_archive_sha256':ARCHIVE,'prior_geometry_zip_sha256':BASE_ZIP,'prior_geometry_json_sha256':BASE_JSON,'verified_input_columns':{p:cols for p,(_,cols) in INPUTS.items()},'island_origin_labels_used':False,'mainland_native_roster_still_required':True,'eligible_islands':928,'matched_pairs':927,'reference_species':2234,'reference_profiles':100,'cluster_vectors_verified':vectors,'scalar_cluster_means':values,'raw_estimate_interval_sets':18,'adjusted_estimate_interval_sets':18,'raw_max_abs_error':max(errors['raw']),'adjusted_max_abs_error':max(errors['adjusted']),'raw_tolerance':RAW_TOL,'adjusted_tolerance_prior_post_diagnosis':ADJ_TOL,'all_36_sets_verified':True,'bootstrap_draws':BOOT,'numeric_environment':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__},'panels':results,'cluster_vectors_exported':False,'source_rights_cleared':False,'reviewer_access_authorized':False,'original_labels_changed':0,'new_biological_hypothesis_test':False,'independent_biological_replication':False,'biological_input_replay_scope':'broad genus-count radius-one n15 only','not_all_claims_reestimated':True}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path);p.add_argument('--baseline',type=Path,required=True);p.add_argument('--capsule',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--authorized-local-inputs',action='store_true');p.add_argument('--expected-capsule-sha256')
    a=p.parse_args();os.umask(0o077);old=baseline(a.baseline);assert not a.output.exists()
    if a.archive:
        assert a.authorized_local_inputs and os.environ.get('GITHUB_ACTIONS','').lower()!='true' and not a.capsule.exists()
        c=stage(a.archive,old);verify(c,old);write(a.capsule,c)
    else:
        assert a.expected_capsule_sha256 and dig(a.capsule)==a.expected_capsule_sha256
        c=json.loads(a.capsule.read_bytes())
    q=verify(c,old);q['private_capsule_sha256']=dig(a.capsule);q['private_capsule_bytes']=a.capsule.stat().st_size
    q['verified_from_capsule_without_raw_input']=a.archive is None
    write(a.output,q);print(json.dumps({k:v for k,v in q.items() if k not in ('panels','verified_input_columns')},sort_keys=True))
