"""Cross-fitted empirical visitor overlap and coflower resources (Mahe).
Each focal network's entire site AND month are excluded from training.
No current network visit counts enter overlap scores.
"""
import argparse,json
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from mahe_public import read,audit
from models import coef
D=Path(__file__).resolve().parent

def profiles(train, min_sites=2, min_months=2, method='context'):
    ans={}
    for code,z in train.groupby('code'):
        z=z[z.visits.gt(0)]
        if z.site.nunique()<min_sites or z.month.nunique()<min_months: continue
        a=z.iloc[:,6:150].to_numpy(float)
        p=(a/a.sum(axis=1,keepdims=True)).mean(axis=0) if method=='context' else a.sum(axis=0)/a.sum()
        ans[code]=p
    return ans

def similarity(a,b):
    return float(np.minimum(a,b).sum())

def morph_similarity(a,b):
    # Uniform weighting over coded plausible states is a sensitivity convention,
    # not estimated probabilities; no exact-match gate.
    return np.mean([len(x&y)/(len(x)*len(y)) for x,y in zip(a,b)])

def assemble(n,trait,method='context',strict=True,min_sites=2,min_months=2,excluded_site=None):
    records=[]
    pairs=[]
    for net,h in n.groupby('network'):
        site,month=h.site.iloc[0],h.month.iloc[0]
        train=n[n.site.ne(site) & (n.month.ne(month) if strict else True)]
        assert not train.site.eq(site).any()
        if strict: assert not train.month.eq(month).any()
        if excluded_site is not None: train=train[train.site.ne(excluded_site)]
        assert net not in train.network.values
        p=profiles(train,min_sites,min_months,method)
        dens=h.set_index('code').density.to_dict()
        for a,b in combinations(sorted(set(h.code)&set(p)&set(trait)),2):
            pairs.append((a,b,morph_similarity(trait[a],trait[b]),similarity(p[a],p[b])))
        for _,z in h.iterrows():
            s=z.code; other=sum(v for q,v in dens.items() if q!=s)
            if s not in p or other<=0: continue
            known={q:v for q,v in dens.items() if q!=s and q in p}
            if not known: continue
            shared=sum(v*similarity(p[s],p[q]) for q,v in known.items())
            kd=sum(known.values()); unknown=other-kd
            mt={q:v for q,v in dens.items() if q!=s and q in trait}
            md=sum(mt.values())
            morph=sum(v*morph_similarity(trait[s],trait[q]) for q,v in mt.items())/md if s in trait and md>0 else np.nan
            matched={q:v for q,v in known.items() if q in trait}
            mh=sum(matched.values())
            morph_common=sum(v*morph_similarity(trait[s],trait[q]) for q,v in matched.items())/mh if s in trait and mh>0 else np.nan
            shared_common=sum(v*similarity(p[s],p[q]) for q,v in matched.items())/mh if mh>0 else np.nan
            records.append(dict(code=s,network=net,site=site,month=month,density=z.density,other=other,visits=z.visits,
                y=np.log1p(z.rate),log_focal=np.log(z.density),log_other=np.log(other),
                share=shared/kd,lower=shared/other,upper=min(1,(shared+max(0,unknown))/other),
                coverage=kd/other,morph=morph,morph_coverage=md/other,morph_common=morph_common,
                share_common=shared_common,common_coverage=mh/other,n_neighbors=len(known),
                log_shared=np.log1p(shared)))
    d=pd.DataFrame(records)
    pairs=pd.DataFrame(pairs,columns=['a','b','morph','overlap']).groupby(['a','b'],as_index=False).mean()
    rho=spearmanr(pairs.morph,pairs.overlap).statistic if len(pairs)>2 else None
    return d,dict(unique_pairs=len(pairs),spearman_rho=rho,interpretation='descriptive only; species pairs not independent')

def fit(d,feature,network=True,extra=''):
    fe='C(network)' if network else 'C(site) + C(month)'
    return coef(d,feature,f'y ~ {feature} + log_focal + log_other + C(code) + {fe}'+extra)

def describe(d):
    return dict(rows=len(d),species=d.code.nunique(),sites=d.site.nunique(),networks=d.network.nunique(),zero_visits=int(d.visits.eq(0).sum()),median_coverage=float(d.coverage.median()),median_overlap=float(d.share.median()))

def nested_site_prediction(n,trait):
    # Site is excluded both from training outcomes and all training profiles.
    # Compare within-network relative log rates, not absolute transfer.
    # Network centering uses held-out targets only to define the observed relative outcome,
    # never in fitting. Species absent from training cannot be predicted.
    rows=[]
    for site in sorted(n.site.unique()):
        d,_=assemble(n,trait,excluded_site=site)
        d=d[d.coverage.ge(.8-1e-12)].copy()
        train=d[d.site.ne(site)].copy()
        test=d[d.site.eq(site)&d.code.isin(train.code)].copy()
        # Remove networks without within-network contrasts.
        train=train[train.groupby('network').code.transform('size').ge(2)]
        test=test[test.groupby('network').code.transform('size').ge(2)]
        if len(test)<5 or len(train)<20: continue
        species=sorted(train.code.unique())
        test=test[test.code.isin(species)]
        test=test[test.groupby('network').code.transform('size').ge(2)]
        if len(test)<5: continue
        def design(z,features):
            x=z[features].copy()
            for code in species[1:]: x['sp_'+code]=z.code.eq(code).astype(float)
            return (x-x.groupby(z.network).transform('mean')).to_numpy()
        def target(z):return (z.y-z.groupby('network').y.transform('mean')).to_numpy()
        y=target(train); yt=target(test)
        pred=[]
        for features in [['log_focal','log_other'],['log_focal','log_other','share']]:
            x=design(train,features); xt=design(test,features)
            b,_,rank,_=np.linalg.lstsq(x,y,rcond=None)
            if rank!=x.shape[1]:break
            pred.append(float(np.mean((yt-xt@b)**2)))
        if len(pred)==2:
            rows.append(dict(site=site,n=len(test),baseline_mse=pred[0],overlap_mse=pred[1]))
    N=sum(r['n'] for r in rows)
    base=np.sqrt(sum(r['n']*r['baseline_mse'] for r in rows)/N) if N else None
    aug=np.sqrt(sum(r['n']*r['overlap_mse'] for r in rows)/N) if N else None
    return dict(sites=len(rows),rows=N,baseline_rmse=base,overlap_rmse=aug,
                sites_improved=sum(r['overlap_mse']<r['baseline_mse'] for r in rows),folds=rows)

def main(xlsx,traits_path):
    raw=read(xlsx)
    n=raw.rename(columns={'Plant species ID':'code','Network ID':'network','Floral abundance':'density','Site':'site','Month':'month'})
    t=pd.read_csv(traits_path,sep='\t',keep_default_na=False)
    trait={r.code:tuple(set(r[c].split('|')) for c in ['colour','form','symmetry']) for _,r in t.iterrows() if all(r[c] for c in ['colour','form','symmetry']) and r.code!='Maba'}
    out={'source':audit(raw),'design':'site AND month held out; empirical visitor overlap (sum of minima of normalized visitor distributions); context-equal weights; primary fraction of known coflower resource weighted by overlap; coverage >=80%; at least 2 positive training sites and months for each plant; descriptive, not causal','analyses':{}}
    for name,method,strict,ms,mm in [('primary','context',True,2,2),('pooled_counts','counts',True,2,2),('leave_site_only','context',False,2,2),('strong_training','context',True,3,3)]:
        d,pairs=assemble(n,trait,method,strict,ms,mm)
        z=d[d.coverage.ge(.8-1e-12)].copy()
        o={'eligible':describe(d),'primary_gate':describe(z),'pair_bridge':pairs,'models':{}}
        for network in [True,False]:
            o['models']['network_FE' if network else 'site_month_FE']=fit(z,'share',network)
        if name=='primary':
            for label,w in [('coverage50',d[d.coverage.ge(.5-1e-12)]),('coverage95',d[d.coverage.ge(.95-1e-12)]),('complete',d[d.coverage.ge(1-1e-12)])]:
                o['models'][label]=fit(w,'share')
            for feat in ['lower','upper','log_shared']:
                o['models'][feat]=fit(z,feat)
            common=z[z.common_coverage.ge(.8-1e-12)&z.morph_common.notna()].copy()
            o['common_panel']=describe(common)
            o['models']['morph_common']=fit(common,'morph_common')
            o['models']['share_common']=fit(common,'share_common')
            o['models']['joint_shared']=fit(common,'share_common',extra=' + morph_common')
            o['models']['joint_morph']=fit(common,'morph_common',extra=' + share_common')
        out['analyses'][name]=o
    out['nested_site_prediction']=nested_site_prediction(n,trait)
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('xlsx');p.add_argument('--traits',default=str(D.parent/'b_mahe_flora_v42'/'traits.tsv'));p.add_argument('--out',default=str(D/'results.json'));a=p.parse_args()
    out=main(a.xlsx,a.traits)
    Path(a.out).write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item())+'\n')
    for name,o in out['analyses'].items():
        print(name,o['primary_gate'],o['pair_bridge'])
        for k,m in o['models'].items():
            print(k, None if m is None else (m['beta'],m['cluster_site_species_ci'],m['leave_site']))
