"""v101: functional reorganization, not a causal decomposition.
Only aggregate outputs leave the runner. No family/genus imputation.
"""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.linalg import solve_triangular

PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4']
MIN_N=5
def rao(p):
    # Each axis equal weight; unbiased mean pairwise Hamming distance (distinct taxa).
    n=len(p)
    if n<2:return np.nan
    return float(np.mean([(n*n-(p[c].value_counts().to_numpy()**2).sum())/(n*(n-1)) for c in ['color','sym']]))
def decompose(n,i):
    a,b=len(n),len(i);N=a+b
    if a<2 or N<2:return None
    qn=rao(n);qi=rao(i) if b>=2 else 0.
    cross=float(np.mean([1-sum(n[c].value_counts(normalize=True).mul(i[c].value_counts(normalize=True),fill_value=0)) for c in ['color','sym']])) if b else 0.
    w1=a*(a-1)/(N*(N-1));w2=b*(b-1)/(N*(N-1));w3=2*a*b/(N*(N-1))
    q=rao(pd.concat([n,i]));terms=np.array([w2*(qi-qn),w3*(cross-qn)])
    assert np.isclose(q-qn,terms.sum(),atol=1e-9)
    return dict(q_native=qn,q_combined=q,delta=q-qn,within_intro=terms[0],cross_intro=terms[1],
                q_intro=qi if b>=2 else np.nan,q_cross=cross if b else np.nan,
                introduced_fraction=b/N,flower_n=a,flower_i=b)

def family_contribution(g):
    # Ordered pair attribution: half of each unordered distance to each endpoint.
    N=len(g)
    if N<2:return pd.Series(dtype=float)
    score=sum((N-g[k].map(g[k].value_counts()).to_numpy())/(N*(N-1)) for k in ['color','sym'])/2
    f=pd.Series(score,index=g.index).groupby(g.wfam).sum()
    assert np.isclose(f.sum(),rao(g),atol=1e-9)
    return f
def fit(d,outcome,terms,controls,category=None,min_n=30,min_blocks=10):
    # All compared models use identical complete cases; block-cluster robust OLS.
    cols=[outcome,*terms,*controls,'spatial_block']+([category] if category else [])
    z=d[cols].replace([np.inf,-np.inf],np.nan).dropna()
    n=len(z);g=z.spatial_block.nunique()
    base=dict(n=n,blocks=int(g))
    if n<min_n or g<min_blocks:return dict(status='support_stop',**base)
    x=z[terms+controls].astype(float);sd=x.std(ddof=0)
    if (sd[terms]<1e-10).any():return dict(status='constant_term',**base)
    x=x.loc[:,sd>1e-10];x=(x-x.mean())/sd[x.columns]
    if category:
        cats=pd.get_dummies(z[category],drop_first=True,dtype=float)
        x=pd.concat([x,cats],axis=1)
    X=np.column_stack([np.ones(n),x]);y=z[outcome].to_numpy(float)
    p=X.shape[1]
    if n-p<10 or np.linalg.matrix_rank(X)<p:return dict(status='rank_stop',**base)
    b=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@b
    bread=np.linalg.inv(X.T@X);s=np.array([X[z.spatial_block.eq(k)] .T@e[z.spatial_block.eq(k)] for k in z.spatial_block.unique()])
    V=bread@(s.T@s)@bread*(g/(g-1))*((n-1)/(n-p));se=np.sqrt(np.maximum(0,np.diag(V)));crit=t.ppf(.975,g-1)
    rss=e@e;out={}
    for k in terms:
        j=list(x.columns).index(k)+1
        A=np.delete(X,j,axis=1);r=y-A@np.linalg.lstsq(A,y,rcond=None)[0];r0=r@r
        out[k]=dict(beta=float(b[j]),lo=float(b[j]-crit*se[j]),hi=float(b[j]+crit*se[j]),
                    partial_r2=float(max(0,(r0-rss)/r0)) if r0>1e-15 else None)
    return dict(status='fit',**base,effects=out)

def self_test():
    n=pd.DataFrame({'color':['white','white','red'],'sym':['rad','rad','bi']})
    i=pd.DataFrame({'color':['yellow','white'],'sym':['bi','rad']})
    d=decompose(n,i);assert np.isclose(d['delta'],d['within_intro']+d['cross_intro'])
    assert np.isclose(rao(n),2/3)
    assert np.isclose(family_contribution(n.assign(wfam=['A','A','B'])).sum(),rao(n))
    d=decompose(n,i.iloc[:0]);assert d['delta']==0 and d['cross_intro']==0
    rng=np.random.default_rng(101);x=rng.normal(size=100)
    z=pd.DataFrame({'y':2*x+rng.normal(size=100)*.1,'x':x,'z':rng.normal(size=100),'spatial_block':np.repeat(np.arange(20),5)})
    f=fit(z,'y',['x'],['z']);assert f['status']=='fit' and f['effects']['x']['lo']>0
    print('B101_SELF_TEST_PASS',flush=True)

def load_v100():
    loc=Path(__file__).resolve().parents[1]/'b_fd_exposure_replacement_v100'
    sys.path.insert(0,str(loc))
    spec=importlib.util.spec_from_file_location('v100',loc/'run.py')
    v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v);return v

def stable_origin(o):
    o=o.dropna(subset=['acc','wfam','l3']).copy()
    # Duplicate aliases collapsed; inconsistent origin or family excluded.
    z=o[['island_id','acc','origin_status','wfam','l3']].drop_duplicates()
    return z[~z.duplicated(['island_id','acc'],keep=False)].copy()

def main(a):
    import pyreadr
    v=load_v100();v67=v.v67
    w=pyreadr.read_r(str(a.wcvp/'wcvp_names.rda'));mapping=v67.registry(w[next(iter(w))]);del w
    disp,traits,audit=v.trait_inputs(a,mapping)
    l=pd.read_csv(a.selfing,dtype=str)
    l=l[l.resolution_status.eq('resolved')&l.selected_quality.str.lower().isin(['high','medium'])&l.trait_name.eq('flower_primary_color')]
    if 'multistate' in l:l=l[l.multistate.str.lower().eq('false')]
    # Restrict to single-valued normalized color cells; exclude unknown labels.
    l=l[l.normalized_value.notna()&~l.normalized_value.str.lower().isin(['unknown','uncertain','other','mixed','multicolor'])]
    colors,ca=v67.reconcile(l,'accepted_species','normalized_value',mapping)
    sym,sa=v67.reconcile(pd.read_csv(a.symmetry),'accepted_species','raw_symmetry',mapping,{'BiSymmetry','RadSymmetry'})
    fl=pd.concat([colors.set_index('accepted_species').normalized_value.rename('color'),sym.set_index('accepted_species').raw_symmetry.rename('sym')],axis=1)
    o=stable_origin(pd.read_pickle(a.native))
    N=o[o.origin_status.eq('native')].groupby('island_id').acc.nunique().rename('N')
    geo=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2','island_latitude','island_longitude']).drop_duplicates('island_id').set_index('island_id')
    geo=geo.join(pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id'),how='inner').join(N).dropna()
    geo=geo[geo.N.ge(50)&geo.area_km2.gt(0)&geo.distance_to_continent_km.ge(0)].copy()
    reg=o[['island_id','l3']].drop_duplicates();assert not reg.island_id.duplicated().any()
    geo=geo.join(reg.set_index('island_id'))
    geo['li']=np.log10(1+geo.distance_to_continent_km);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N)
    o=o[o.island_id.isin(geo.index)].copy()
    out=dict(trait_audit=audit,flower=dict(color=ca,sym=sa,matched_both=int(fl.dropna().shape[0]),color_states=fl.color.value_counts().to_dict()),
             origin=o.origin_status.value_counts().to_dict(),regions=geo.analysis_regime.value_counts().to_dict())
    o=o.join(fl,on='acc');o['knownflower']=o.color.notna()&o.sym.notna()
    o['hydro']=o.acc.map(disp).map({'Hydrochory':1.,'Zoochory':0.,'Autochory':0.,'Anemochory':0.})
    for axis in ['distance','af_fs','af_sfl','experimental_af_any','auto','sc']:
        o[axis]=o.acc.map(traits[axis]) if axis in traits else np.nan
    table=v.reconciled(pd.read_csv(a.fd/'fixed'/'species.csv'),mapping)
    admitted=set(table.loc[table['mode'].eq('all')&table.webs.ge(3)&table.sources.ge(2),'acc'])
    tab=table[table['mode'].eq('all')&table.acc.isin(admitted)].set_index('acc')
    o=o.join(tab[['family','exposure','replacement','degree','singleton']],on='acc')
    bad=~o.wfam.str.casefold().eq(o.family.str.casefold());o.loc[bad,['exposure','replacement','degree','singleton']]=np.nan
    known=o[o.origin_status.isin(['native','introduced'])].copy()
    metrics=['hydro','distance','exposure','replacement','af_fs','af_sfl','experimental_af_any','auto','sc']
    # Same family roster, no substitution of missing species by family mean.
    results=[];covrows=[];metricrows=[];community=[];family_pairs=[];pair_islands=[]
    def group_data(df,scope):
        rows=[]
        for key,g in df.groupby(['island_id'] if scope=='all' else ['island_id','wfam'],sort=False):
            island=key[0];fam='ALL' if scope=='all' else key[1]
            n=g[g.origin_status.eq('native')];i=g[g.origin_status.eq('introduced')]
            nn=n[n.knownflower];ii=i[i.knownflower]
            d=dict(island_id=island,family=fam,native=len(n),introduced=len(i),native_scored=len(nn),intro_scored=len(ii),
                   native_cov=len(nn)/len(n) if len(n) else np.nan,intro_cov=len(ii)/len(i) if len(i) else np.nan)
            # Zero known introductions is not assumed to mean zero introduced species.
            if len(nn)>=MIN_N and (len(i)==0 or len(ii)>=1):
                d.update(decompose(nn,ii))
            for k in metrics:
                x=n[k].dropna();y=i[k].dropna();d[k+'_n']=len(x);d[k+'_i']=len(y)
                d[k+'_native']=float(x.mean()) if len(x)>=MIN_N else np.nan
                d[k+'_combined']=float(pd.concat([x,y]).mean()) if len(x)>=MIN_N and (not len(i) or len(y)) else np.nan
            rows.append(d)
        return pd.DataFrame(rows).join(geo,on='island_id')
    # Before family loops prefilter on n islands to reduce null cells and runtime.
    freq=known.groupby('wfam').island_id.nunique();fams=set(freq[freq>=30].index)
    census=known.groupby(['wfam','origin_status']).agg(islands=('island_id','nunique'),species=('acc','nunique'),records=('acc','size'),flower_records=('knownflower','sum')).reset_index()
    a.output.mkdir(parents=True,exist_ok=True);census.to_csv(a.output/'ALL_FAMILY_CENSUS.csv',index=False)
    out['families_total']=int(freq.size);out['families_eligible_for_screen']=len(fams)
    for scope,df in [('all',known),('family',known[known.wfam.isin(fams)])]:
        d=group_data(df,scope)
        for (fam,regime),g in d.groupby(['family','analysis_regime']):
            base=dict(family=fam,regime=regime)
            covrows.append(dict(**base,islands=len(g),blocks=g.spatial_block.nunique(),
              native_records=int(g.native.sum()),introduced_records=int(g.introduced.sum()),
              native_flower_records=int(g.native_scored.sum()),intro_flower_records=int(g.intro_scored.sum()),
              **{k+'_native_records':int(g[k+'_n'].sum()) for k in metrics},
              **{k+'_intro_records':int(g[k+'_i'].sum()) for k in metrics}))
            # Report native and union metrics on IDENTICAL islands with scored native and introduced records.
            if 'delta' in g:
                q=g.dropna(subset=['delta']).copy()
                for panel,qq in [('scored',q),('coverage50',q[q.native_cov.ge(.5)&(q.introduced.eq(0)|q.intro_cov.ge(.5))])]:
                    for y in ['q_native','q_combined','delta','within_intro','cross_intro','introduced_fraction']:
                        f=fit(qq,y,['li'],['la','ln']+PCS,category='l3')
                        row=dict(**base,panel=panel,metric=y,n=f['n'],blocks=f['blocks'],status=f['status'],
                                 mean=float(qq[y].mean()) if len(qq) else np.nan,**f.get('effects',{}).get('li',{}))
                        results.append(row)
            for k in metrics:
                for origin in ['native','combined']:
                    y=k+'_'+origin
                    f=fit(g,y,['li'],['la','ln']+PCS,category='l3')
                    metricrows.append(dict(**base,metric=k,origin=origin,n=f['n'],blocks=f['blocks'],status=f['status'],**f.get('effects',{}).get('li',{})))
        print('B101_SCOPE',scope,len(d),d.family.nunique(),flush=True)
        if scope=='all' and 'delta' in d:
            for island,g in known[known.island_id.isin(d.loc[d.delta.notna(),'island_id'])].groupby('island_id'):
                q=g[g.knownflower];n=q[q.origin_status.eq('native')]
                cn=family_contribution(n);ca=family_contribution(q)
                diff=ca.sub(cn,fill_value=0)
                assert np.isclose(diff.sum(),rao(q)-rao(n),atol=1e-9)
                pair_islands.append(island)
                for fam in diff.index:
                    family_pairs.append(dict(island_id=island,family=fam,native=cn.get(fam,0.),combined=ca.get(fam,0.),delta=diff[fam]))
    # Community-wide Rao attribution includes between-family pairs and sums exactly.
    # Absent scored families are zero on the common island roster, not imputed trait values.
    attributed=[]
    fp=pd.DataFrame(family_pairs)
    if len(fp):
        for fam,g in fp.groupby('family'):
            h=geo.loc[pair_islands].join(g.set_index('island_id')[['native','combined','delta']]).copy()
            h[['native','combined','delta']]=h[['native','combined','delta']].fillna(0.)
            for regime,r in h.groupby('analysis_regime'):
                for y in ['native','combined','delta']:
                    f=fit(r,y,['li'],['la','ln']+PCS,category='l3')
                    attributed.append(dict(family=fam,regime=regime,metric=y,mean=float(r[y].mean()),n=f['n'],blocks=f['blocks'],status=f['status'],**f.get('effects',{}).get('li',{})))
    pd.DataFrame(attributed).to_csv(a.output/'FAMILY_RAO_ATTRIBUTION.csv',index=False)
    # Joint analysis of community floral FD: all four measured predictors on common plant roster.
    # Same exact roster used for outcome and all predictor means; no cross-panel sample substitution.
    for af in ['af_fs','af_sfl','experimental_af_any','auto']:
        cols=['hydro','exposure','replacement',af,'degree','singleton']
        z=known[known.knownflower].dropna(subset=cols)
        for island,g in z.groupby('island_id'):
            if len(g)<8 or g.origin_status.eq('native').sum()<5:continue
            community.append(dict(island_id=island,axis=af,n=len(g),q=rao(g),intro=g.origin_status.eq('introduced').mean(),
                                  **{k:float(g[k].mean()) for k in cols}))
    cd=pd.DataFrame(community);joint=[]
    if len(cd): cd=cd.join(geo,on='island_id')
    for af in ['af_fs','af_sfl','experimental_af_any','auto']:
        for regime in sorted(geo.analysis_regime.unique()):
            g=cd[cd.axis.eq(af)&cd.analysis_regime.eq(regime)] if len(cd) else cd
            f=fit(g,'q',['hydro','exposure','replacement',af,'intro'],['degree','singleton','li','la','ln']+PCS,category='l3') if len(g) else dict(status='support_stop',n=0,blocks=0)
            joint.append(dict(af=af,regime=regime,**f))
    # Species-level recording slopes on common native/introduced region support; exact FD plant-tree covariance.
    C=pd.read_csv(a.fd/'FD_PLANT_COV.csv',index_col=0);tx=pd.DataFrame({'raw':C.index});tx['acc']=v67.norm(tx.raw).map(mapping)
    tx=tx[tx.acc.notna()&~tx.acc.duplicated(keep=False)].set_index('acc');C=C.loc[tx.raw,tx.raw];C.index=tx.index;C.columns=tx.index
    fmap=v67.unique_map(o,'acc','wfam')
    species_out=[]
    for regime,h in geo.groupby('analysis_regime'):
        rr=h.groupby('l3').li.agg(['size','nunique']);h=h[h.l3.isin(rr[(rr['size']>=5)&(rr['nunique']>=2)].index)].copy()
        if len(h)<20 or h.li.std(ddof=0)==0:continue
        h['li']=(h.li-h.li.mean())/h.li.std(ddof=0)
        for origin in ['native','introduced']:
            u=known[known.island_id.isin(h.index)&known.origin_status.eq(origin)]
            rec=[]
            for sp,g in u[u.acc.isin(admitted&set(C.index))].groupby('acc'):
                hh=h[h.l3.isin(g.l3.unique())];s=v.v86.stage1(hh,hh.index.isin(g.island_id))
                if np.isfinite(s):rec.append((sp,s))
            d=pd.DataFrame(rec,columns=['acc','score']).set_index('acc')
            d['family_wcvp']=d.index.map(fmap);d['hydro']=d.index.map(disp).map({'Hydrochory':1.,'Zoochory':0.,'Autochory':0.,'Anemochory':0.})
            for af in ['af_fs','af_sfl','experimental_af_any','auto']:
                d[af]=d.index.map(traits[af]) if af in traits else np.nan
            for mode in ['all','noBombus','no4']:
                x=d.join(table[table['mode'].eq(mode)].set_index('acc'),how='inner')
                x=x[x.family_wcvp.str.casefold().eq(x.family.str.casefold())]
                for af in ['none','af_fs','af_sfl','experimental_af_any','auto']:
                    terms=['hydro','exposure','replacement']+([] if af=='none' else [af])
                    controls=['degree','singleton','symmetry']
                    zz=x.dropna(subset=terms+controls+['score']).copy()
                    n=len(zz);fams=zz.family.nunique();genera=zz.index.str.split().str[0].nunique()
                    r=dict(regime=regime,origin=origin,mode=mode,af=af,n=n,families=fams,genera=genera,status='support_stop')
                    if n>=30 and fams>=8 and genera>=12:
                        xx=zz[terms+controls].astype(float);sd=xx.std(ddof=0)
                        if (sd[terms]>1e-10).all():
                            xx=xx.loc[:,sd>1e-10];xx=(xx-xx.mean())/sd[xx.columns]
                            X=np.column_stack([np.ones(n),xx]);y=zz.score.to_numpy()
                            if n-X.shape[1]>=10 and np.linalg.matrix_rank(X)==X.shape[1] and np.linalg.cond(X)<50:
                                c=C.loc[zz.index,zz.index].to_numpy()
                                r['status']='fit';r['models']={}
                                for lam in [0,.5,.9]:
                                    f=v.v86.v66.pgls(y,X,c,lam);yw=solve_triangular(f['L'],y,lower=True);Xw=solve_triangular(f['L'],X,lower=True);e=yw-Xw@f['b'];rss=e@e
                                    eff={}
                                    for term in terms:
                                        j=list(xx.columns).index(term)+1;A=np.delete(Xw,j,axis=1);e0=yw-A@np.linalg.lstsq(A,yw,rcond=None)[0];rss0=e0@e0
                                        eff[term]=dict(beta=float(f['b'][j]),lo=float(f['lo'][j]),hi=float(f['hi'][j]),partial_r2=float(max(0,(rss0-rss)/rss0)) if rss0>1e-15 else None)
                                    r['models'][str(lam)]=eff
                                # Excluding Fabaceae on fixed original complete-case roster, not a matched family contrast.
                                mask=~zz.family.str.casefold().eq('fabaceae').to_numpy()
                                if mask.sum()>=30 and np.linalg.matrix_rank(X[mask])==X.shape[1]:
                                    f=v.v86.v66.pgls(y[mask],X[mask],c[np.ix_(mask,mask)],.5)
                                    r['without_fabaceae']={term:dict(beta=float(f['b'][j]),lo=float(f['lo'][j]),hi=float(f['hi'][j])) for term in terms for j in [list(xx.columns).index(term)+1]}
                    species_out.append(r)
    a.output.mkdir(parents=True,exist_ok=True)
    for name,rows in [('FD_REORGANIZATION',results),('COVERAGE',covrows),('TRAIT_COMPOSITION',metricrows)]:
        pd.DataFrame(rows).to_csv(a.output/(name+'.csv'),index=False)
    out['joint_community']=joint;out['species_models']=species_out
    out['family_regimes']=len(covrows);out['fd_fit_count']=sum(r['status']=='fit' for r in results);out['metric_fit_count']=sum(r['status']=='fit' for r in metricrows)
    out['community_fit_count']=sum(r['status']=='fit' for r in joint);out['species_fit_count']=sum(r['status']=='fit' for r in species_out)
    (a.output/'B101_SUMMARY.json').write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
    print('B101_SUMMARY',json.dumps({k:out[k] for k in ['flower','origin','regions','family_regimes','fd_fit_count','metric_fit_count','community_fit_count','species_fit_count']},default=str),flush=True)
    for r in results:
        if r['family']=='ALL' and r['panel']=='scored':print('B101_FD',json.dumps(r,default=str),flush=True)
    for r in joint:print('B101_JOINT',json.dumps(r,default=str),flush=True)
    for r in species_out:
        if r['mode']=='all':print('B101_SPECIES',json.dumps(r,default=str),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true')
    for k in ['native','geography','islands','dispersal','selfing','wcvp','fd','output','raz','floraveg','pc','crop','symmetry']:p.add_argument('--'+k,type=Path)
    a=p.parse_args()
    if a.self_test:self_test()
    else:main(a)
