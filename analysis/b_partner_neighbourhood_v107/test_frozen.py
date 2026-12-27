"""Final v107 test (requires a committed host table); use v106 estimand and controls."""
import sys, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd

def pairs_test(Y,S,covs,novel,mask_kind,resid,rng,B=1999):
    """For the new-pair estimand preserve old/new strata under label permutations.
    Other panels use exactly the v105 residualized genus-label permutation.
    """
    n=len(S);novel=np.asarray(novel,bool)
    ok=np.isfinite(Y)&np.tril(np.ones((n,n),bool),-1)
    if mask_kind=='novel':ok&=novel[:,None]|novel[None,:]
    rr,cc=np.nonzero(ok);used=np.unique(np.r_[rr,cc])
    out={'pairs':len(rr),'genera_in_pairs':len(used),'new_genera_in_pairs':int(novel[used].sum()),
         'old_old_pairs':int(np.sum(~novel[rr]&~novel[cc])),'new_old_pairs':int(np.sum(novel[rr]!=novel[cc])),
         'new_new_pairs':int(np.sum(novel[rr]&novel[cc]))}
    if not len(rr) or len(used)<3:
        return dict(out,status='support_stop',slope=None,p=None)
    ey,r,c,U=resid(Y,covs,ok,True);x=S[r,c];sx=x.std();ex=x-U@(U.T@x);den=ex@ex
    if not np.isfinite(den) or den<1e-12 or sx<1e-12 or len(r)<=U.shape[1]:
        return dict(out,status='rank_or_variance_stop',slope=None,p=None)
    bt=ex@ey/den;M=np.zeros((n,n));M[r,c]=ex;M+=M.T
    obs=abs(bt)*np.sqrt(den);cnt=0
    for _ in range(B):
        if mask_kind=='novel':
            p=np.arange(n)
            for grp in (np.flatnonzero(novel),np.flatnonzero(~novel)):
                p[grp]=rng.permutation(grp)
        else:p=rng.permutation(n)
        xp=M[np.ix_(p,p)][r,c];xp=xp-U@(U.T@xp)
        cnt+=abs(xp@ey)/np.sqrt(xp@xp+1e-12)>=obs
    return dict(out,status='evaluated',slope=float(bt*sx),p=float((cnt+1)/(B+1)),mean_association=float(Y[ok].mean()))

def self_test():
    # Independent label-permutation test on a known planted pairwise effect:
    # old-old edges MUST be absent from the new-pair test even if enormous.
    n=20;rng=np.random.default_rng(5)
    s=rng.normal(size=(n,n));s=(s+s.T)/2
    novel=np.arange(n)>=10;y=s*.03
    y[:10,:10]=1000
    def residual(Y,X,ok,symm):
        r,c=np.nonzero(ok);F=np.zeros((len(r),n));F[np.arange(len(r)),r]=1;F[np.arange(len(r)),c]+=1
        u,z,_=np.linalg.svd(F,full_matrices=False);u=u[:,z>z[0]*1e-9];v=Y[r,c]
        return v-u@(u.T@v),r,c,u
    q=pairs_test(y,s,[],novel,'novel',residual,np.random.default_rng(105),B=199)
    assert q['old_old_pairs']==0 and q['new_new_pairs']==45 and q['new_old_pairs']==100
    assert q['status']=='evaluated' and q['slope']>0 and q['p']<=.05
    q2=pairs_test(y,np.zeros_like(s),[],novel,'novel',residual,np.random.default_rng(105),B=19)
    assert q2['status']=='rank_or_variance_stop'
    print('V107_PAIR_TEST_PASS')

def main():
    global sys, np, pd
    orig=sys.argv[:]; assert len(orig)==15,len(orig)
    hosts,union,manifest=map(Path,orig[12:15]);meta=json.loads(manifest.read_text())
    for p,k in [(hosts,'hosts_sha256'),(union,'union_sha256')]:
        assert hashlib.sha256(p.read_bytes()).hexdigest()==meta[k],f'frozen digest mismatch {p}'
    assert meta['collection_complete'] is True and meta['collection_run_id']
    # The v106 prelude reuses the entire frozen v105 data and association setup.
    sys.argv=orig[:12]
    src=(Path(__file__).resolve().parents[1]/'b_partner_neighbourhood_v106/run.py').read_text()
    pre=src.split("go(A,'as v105, no habitat',al_,False)")[0]
    assert len(pre)<len(src)
    # All functions/variables created by the v106 script must share a namespace.
    ns={'__file__':__file__,'__name__':'__v106_frozen__'}
    exec(compile(pre,'v106-prelude','exec'),ns)
    sys.argv=orig
    lab=ns['lab'];path=Path(orig[9]);go=ns['go'];A=ns['A'];al_=ns['al_']
    # Run exact old baseline before any new-pair tests to detect data/roster drift.
    go(A,'as v105, no habitat',al_,False);go(A,'DECISION: habitat held',al_)
    old_res=ns['RES']
    ref={'GBIF':(30,367,.0208),'GIFT':(21,161,.0193)}[lab]
    old=old_res[1]
    # v106 recorded slopes to four decimal places. A material input change is
    # disclosed and blocks classification, not silently redefined.
    baseline_ok=(old[1]==ref[0] and old[3]==ref[1] and abs(old[4]-ref[2])<=.0002)
    print('V107_BASELINE',lab,old,'reference',ref,'matched',baseline_ok,flush=True)
    oldmap={k:set(v) for k,v in ns['rz'].items()}
    T=pd.read_csv(hosts);assert {'genus','rhizobia','strains','nod_strains'}<=set(T)
    assert not T.duplicated(['genus','rhizobia']).any()
    assert T.strains.ge(0).all() and T.nod_strains.ge(0).all() and T.nod_strains.le(T.strains).all()
    newmap=T[T.strains.ge(2)].groupby('genus').rhizobia.agg(set).to_dict()
    nodmap=T[T.nod_strains.ge(2)].groupby('genus').rhizobia.agg(set).to_dict()
    umap={g:oldmap.get(g,set())|newmap.get(g,set()) for g in set(oldmap)|set(newmap)}
    frozen=pd.read_csv(union);assert frozen.genus.is_unique
    assert umap==dict(zip(frozen.genus,frozen.rhizobia.str.split('|').map(set))), 'union does not match frozen review and count rule'
    new_genera=set(newmap)-set(oldmap)
    # Covariates exactly matching v106; no changing distance, habitat or phylogeny rules.
    base=ns['base'];dm=ns['dm'];tip=ns['tip'];pdm=ns['pdm'];DR=ns['DR'];eu=ns['eu'];cl=ns['cl'];G=ns['G'];leg=ns['leg'];NOD=ns['NOD']
    rows=[]
    def fit(mapping,kind,label):
        gs=[g for g in leg if g in mapping and NOD.get(g)==1]
        if len(gs)<3:
            rows.append(dict(test=label,status='support_stop',genera=len(gs),pairs=0,slope=None,p=None));return
        sea=base.sea.reindex(gs).fillna(base.sea.reindex(gs).mean()).to_numpy()
        P=np.array([[pdm(tip[a],tip[b]) if a in tip and b in tip and a!=b else np.nan for b in gs] for a in gs]);ms=np.isnan(P)*1.
        if not np.isfinite(P).any():
            rows.append(dict(test=label,status='phylogeny_stop',genera=len(gs),pairs=0,slope=None,p=None));return
        P=np.where(np.isnan(P),np.nanmean(P),P);d=np.array([g in DR for g in gs])*1.
        C=[dm(gs,gs,k) for k in ('seed','height','woody')]+[abs(np.subtract.outer(sea,sea)),P,ms,eu(cl,gs),eu(G,gs),abs(np.subtract.outer(d,d)),np.outer(d,d)]
        if not all(np.isfinite(c).all() for c in C):
            rows.append(dict(test=label,status='covariate_stop',genera=len(gs),pairs=0,slope=None,p=None));return
        S=np.array([[len(mapping[a]&mapping[b])/len(mapping[a]|mapping[b]) for b in gs] for a in gs])
        Y=ns['assoc'](gs,gs,al_);nov=np.array([g in new_genera for g in gs])
        z=pairs_test(Y,S,C,nov,kind,ns['resid'],np.random.default_rng(107),1999)
        z.update(test=label,genera=len(gs),new_genera=int(nov.sum()))
        rows.append(z);print('V107_TEST',lab,json.dumps(z,allow_nan=False),flush=True)
    fit(umap,'all' if lab=='GIFT' else 'novel','PRIMARY_GIFT' if lab=='GIFT' else 'PRIMARY_GBIF_NEW_PAIRS')
    fit(umap,'all','UNION_ALL_PAIRS')
    fit(newmap,'all','GENBANK_ONLY')
    fit(nodmap,'all','NOD_GENE_ONLY')
    E=ns['E'];L1=ns['m'].L1.astype(str).to_numpy()
    for g in np.unique(L1):
        k=L1==g;E[k]-=np.nanmean(E[k],axis=0,keepdims=True)
    fit(umap,'all','UNION_WITHIN_REGION')
    result={'dataset':lab,'baseline_matched':bool(baseline_ok),'baseline_reference':ref,'baseline_observed':old,
            'islands':len(ns['m']),'new_genera_in_frozen_union':len(new_genera),'tests':rows}
    path.parent.mkdir(parents=True,exist_ok=True);pd.DataFrame(rows).to_csv(path,index=False)
    path.with_suffix('.json').write_text(json.dumps(result,indent=2,allow_nan=False))

if __name__=='__main__':
    if sys.argv[1:]==['--self-test']:self_test()
    else:main()
