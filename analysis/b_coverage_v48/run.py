"""Frozen documentation gate; owner-local inputs only, aggregate output."""
import argparse, hashlib, pickle, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import importlib.util
source=Path(__file__).resolve().parents[1]/'b_genus_structure_v47'/'run.py'
if not source.exists():source=Path(__file__).resolve().parent/'run_v47.py'
spec=importlib.util.spec_from_file_location("v47_run",source)
v47=importlib.util.module_from_spec(spec);spec.loader.exec_module(v47)
miss,perm_null,fit,standard,fixture=v47.miss,v47.perm_null,v47.fit,v47.standard,v47.fixture

def run(p,archive,out):
    with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
    ids,adj,rare,common,flor,focus,donors,gift,env,alt=pickle.load(open(p,'rb'))
    with zipfile.ZipFile(archive) as z:
        def read(path,cols=None):return pd.read_csv(z.open(path),compression='gzip' if path.endswith('.gz') else None,usecols=cols)
        cr=read('fixed/canonical/input/chapter1_status_flora.csv.gz',['island_id','accepted_species','status_resolved'])
        mr=read('fixed/source/source/gift_native_mainland_flora.csv.gz',['entity_ID','work_species'])
        eligible=read('fixed/source/source/gift_eligible_mainland_lists.csv',['entity_ID','list_ID'])
        audit=read('fixed/source/source/gift_checklist_fetch_audit.csv')
    assert not cr.duplicated(['island_id','accepted_species']).any() and cr.status_resolved.dtype==bool
    sizes=cr.groupby('island_id').accepted_species.nunique()
    res=cr.groupby('island_id').status_resolved.mean()
    raw=mr.groupby('entity_ID').work_species.agg(set).to_dict()
    el=eligible.groupby('entity_ID').list_ID.agg(set).to_dict()
    success=set(audit.loc[audit.status.eq('ok'),'list_ID'])
    cols=np.where(rare|common)[0]; R=rare[cols]; A=(adj-np.eye(100))[:,cols].astype(int)
    rows=[]
    for i in focus:
        S=sorted(set().union(*(gift.get(j,set()) for j in donors[i])))
        T=flor[i]; y=np.array([s in T for s in S]);g=pd.factorize(np.array([s.split()[0] for s in S]))[0]
        Ng=np.bincount(g);ng=np.bincount(g[y],minlength=len(Ng))
        x=A[[ids[s] for s in S]]; K=x.sum(0);keep=K>0
        Kg=np.zeros((len(Ng),x.shape[1]),int);np.add.at(Kg,g,x)
        obs=(x[y].sum(0)==0).astype(float)
        z=[]
        for seed in [202612251,202612252]:
            a,_,_=perm_null(Ng,Kg,ng,int.from_bytes(hashlib.sha256(f'{seed}:{i}'.encode()).digest()[:8],'big'));z.append(a)
        null=np.mean(z,axis=0)
        def gap(q):return 100*(q[keep&R].mean()-q[keep&~R].mean())
        all_cand=set().union(*(raw.get(j,set()) for j in donors[i])); all_lists=set().union(*(el.get(j,set()) for j in donors[i]))
        d=dict(island=i,region=env.at[i,'analysis_regime'],block=env.at[i,'spatial_block'],source=donors[i][0],
          observed=gap(obs),null=gap(null),residual=gap(obs-null),trait_cov=len(T)/sizes[i],
          documentation=res[i],donor_cov=len(S)/len(all_cand),roster=sizes[i],retrieval=len(all_lists&success)/len(all_lists),retained=y.mean())
        for k in ['log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4']:d[k]=env.at[i,k]
        rows.append(d)
    df=pd.DataFrame(rows);np.testing.assert_allclose(df.groupby('region').residual.mean().reindex(['northern_midlatitude','tropical']),[.928098722,4.477658877],atol=1e-6,rtol=0)
    d=df[df.region.eq('tropical')].copy();assert len(d)==106
    keys=['trait_cov','documentation','donor_cov','roster']
    m=d[keys].median();q=d[keys].quantile(.75)
    trait=d.trait_cov>=m.trait_cov;doc=d.documentation>=m.documentation;donor=d.donor_cov>=m.donor_cov
    masks={'all':np.ones(len(d),bool),'primary_joint_high':trait&doc,'primary_complement':~(trait&doc),'trait_high':trait,'documentation_high':doc,'top_quartile_joint':(d.trait_cov>=q.trait_cov)&(d.documentation>=q.documentation),'joint_plus_donor_high':trait&doc&donor,'roster_high':d.roster>=m.roster,'donor_high':donor}
    # Aggregates only; no private island rows.
    rec=[]
    for name,mask in masks.items():
        s=d[mask]
        if len(s)==0:continue
        v=fit(s.residual,np.ones((len(s),1)),[s.block,s.source],0)
        rec.append(dict(subset=name,n=len(s),blocks=s.block.nunique(),sources=s.source.nunique(),observed=s.observed.mean(),null=s.null.mean(),residual=s.residual.mean(),lower=v[-2] if v else np.nan,upper=v[-1] if v else np.nan,**{k+'_median':s[k].median() for k in keys}))
    a=pd.DataFrame(rec);a.to_csv(out/'SUBSETS.csv',index=False)
    desc=[]
    for k in keys+['retrieval']:
        desc.append(dict(metric=k,min=d[k].min(),q25=d[k].quantile(.25),median=d[k].median(),q75=d[k].quantile(.75),max=d[k].max()))
    pd.DataFrame(desc).to_csv(out/'COVERAGE.csv',index=False)
    x=np.c_[np.ones(len(d)),*[standard(d[k]) for k in keys[:3]],*[standard(d[k]) for k in ['log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4','retained']]]
    slopes=[]
    for j,k in enumerate(keys[:3],1):
        for model,X,term in [('marginal',x[:,[0,j]],1),('joint_adjusted',x,j)]:
            v=fit(d.residual,X,[d.block,d.source],term)
            if v:slopes.append([k,model,*v])
    pd.DataFrame(slopes,columns='metric model n blocks sources estimate lower upper'.split()).to_csv(out/'SLOPES.csv',index=False)
    print(a.to_string(index=False));print(pd.DataFrame(desc).to_string(index=False))
if __name__=='__main__':
    fixture()
    p=argparse.ArgumentParser();p.add_argument('--private-pickle',type=Path);p.add_argument('--archive',type=Path);p.add_argument('--output',type=Path);a=p.parse_args()
    if a.private_pickle:run(a.private_pickle,a.archive,a.output)
    else:print('Frozen null fixture passed')
