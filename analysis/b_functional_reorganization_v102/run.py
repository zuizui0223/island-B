"""v102: trait composition turnover and tiered observed-support mechanism tests.
Only aggregate outputs leave the runner. No family/genus imputation.
"""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t, f as fdist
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

    a.output.mkdir(parents=True,exist_ok=True)
    profiles=[];scalar=[];tiered=[];family_effects=[];family_models=[]
    origin_counts=known.groupby(['island_id','origin_status']).acc.nunique().unstack(fill_value=0)
    # Joint categories; use only five unambiguous single color classes in primary.
    clear=['white','yellow_orange','red_pink','blue_purple','green_brown_inconspicuous']
    for panel in ['clear','inclusive']:
        q=known[known.knownflower].copy()
        if panel=='clear':q=q[q.color.isin(clear)]
        q['cell']=q.color+'__'+q.sym
        categories=sorted(q.cell.unique())
        print('B102_CATEGORIES',panel,categories,flush=True)
        counts=q.groupby(['island_id','origin_status','cell']).size().unstack(fill_value=0).reindex(columns=categories,fill_value=0)
        N=counts.xs('native',level='origin_status').reindex(geo.index,fill_value=0)
        I=counts.xs('introduced',level='origin_status').reindex(geo.index,fill_value=0)
        nn=N.sum(axis=1);ni=I.sum(axis=1);tot=nn+ni
        pn=N.div(nn.replace(0,np.nan),axis=0);pi=I.div(ni.replace(0,np.nan),axis=0);pu=(N+I).div(tot.replace(0,np.nan),axis=0)
        delta=pu-pn;valid=nn.ge(20)&ni.ge(5)
        assert np.allclose(delta[valid],(pi-pn).mul(ni/tot,axis=0)[valid])
        covn=nn/origin_counts.native.reindex(geo.index);covi=ni/origin_counts.introduced.reindex(geo.index).replace(0,np.nan)
        # Exact conditional random-label expectation under fixed roster and count.
        label_obs=((pi-pn)**2).sum(axis=1,min_count=len(categories))
        label_exp=(tot**2/(nn*ni*(tot-1)))*(1-(pu**2).sum(axis=1))
        tv=.5*delta.abs().sum(axis=1,min_count=len(categories))
        assert (tv[valid]>=0).all() and (tv[valid]<=1+1e-9).all()
        for regime,h in geo.groupby('analysis_regime'):
            for coverage in ['count','coverage50']:
                nmask=nn.ge(20);pmask=valid.copy()
                if coverage=='coverage50':
                    nmask=nmask&covn.ge(.5);pmask=pmask&covn.ge(.5)&covi.ge(.5)
                for outcome,Y,mask in [('native_all',pn,nmask),('native_paired',pn,pmask),('combined_paired',pu,pmask),('added',delta,pmask)]:
                    z=h.loc[h.index.intersection(mask[mask].index)]
                    r=multifit(z,Y.loc[z.index],categories)
                    profiles.append(dict(panel=panel,coverage=coverage,regime=regime,outcome=outcome,**r))
                z=h.loc[h.index.intersection(pmask[pmask].index)].copy()
                z['tv']=tv;z['label_excess']=label_obs-label_exp;z['introduced_fraction']=ni/tot
                for outcome in ['tv','label_excess','introduced_fraction']:
                    r=fit(z,outcome,['li'],['la','ln']+PCS,category='l3')
                    scalar.append(dict(panel=panel,coverage=coverage,regime=regime,outcome=outcome,mean=float(z[outcome].mean()) if len(z) else None,**r))
    # Correct primary four-regime multiple testing within each of two predeclared endpoints.
    for outcome in ['native_all','added']:
        rr=[r for r in profiles if r['panel']=='clear' and r['coverage']=='count' and r['outcome']==outcome and r['status']=='fit']
        p=sorted(rr,key=lambda r:r['p']);m=4;cur=1.
        for j,r in reversed(list(enumerate(p))):
            cur=min(cur,r['p']*m/(j+1));r['p_bh4']=cur
    # Tiered common-roster analysis, no filling missing selfing or network data.
    # For each tier use the same exact species for FD, means and fitted model.
    tiers={'dispersal':['hydro'],'dispersal_distance':['distance'],'fd':['exposure','replacement'],
           'dispersal_fd':['hydro','exposure','replacement'],'dispersal_distance_fd':['distance','exposure','replacement'],
           'af_fs':['af_fs'],'af_sfl':['af_sfl'],'experimental_af':['experimental_af_any'],'auto':['auto']}
    for af in ['af_fs','af_sfl','experimental_af_any','auto']:
        tiers['full_'+af]=['hydro','exposure','replacement',af]
    q=known[known.knownflower&known.color.isin(clear)].copy()
    for label,terms in tiers.items():
        controls=['degree','singleton'] if 'exposure' in terms else []
        z=q.dropna(subset=terms+controls);rows=[]
        for island,g in z.groupby('island_id'):
            n=g.origin_status.eq('native').sum()
            if len(g)<8 or n<5:continue
            d=dict(island_id=island,n=len(g),q=rao(g),intro=g.origin_status.eq('introduced').mean(),
                   **{k:float(g[k].mean()) for k in terms+controls})
            rows.append(d)
        d=pd.DataFrame(rows)
        if len(d):d=d.join(geo,on='island_id')
        for regime in sorted(geo.analysis_regime.unique()):
            g=d[d.analysis_regime.eq(regime)] if len(d) else d
            r=fit(g,'q',terms+['intro'],controls+['li','la','ln']+PCS,category='l3') if len(g) else dict(status='support_stop',n=0,blocks=0)
            support=z[z.island_id.isin(geo.index[geo.analysis_regime.eq(regime)])]
            tiered.append(dict(tier=label,regime=regime,matched_species=int(support.acc.nunique()),matched_records=len(support),candidate_islands=int(support.island_id.nunique()),**r))
    # Independent family-level bridge. Family affiliation exact; source-supported fd
    # scores averaged across species, not assigned to individual island species.
    fmap=v67.unique_map(known,'acc','wfam')
    ta=table[table['mode'].eq('all')&table.webs.ge(2)&table.sources.ge(2)].copy()
    ta['wfam']=ta.acc.map(fmap);ta=ta[ta.wfam.str.casefold().eq(ta.family.str.casefold())].copy();ta['genus']=ta.acc.str.split().str[0]
    famfd=ta.groupby('wfam').agg(fd_n=('acc','nunique'),fd_genera=('genus','nunique'),exposure=('exposure','mean'),replacement=('replacement','mean'),degree=('degree','mean'))
    famfd=famfd[famfd.fd_n.ge(3)&famfd.fd_genera.ge(2)]
    # Native family share over all regionally native recorded plants, including
    # zeros for absence from scored island list (not confirmed ecological absence).
    nat=known[known.origin_status.eq('native')].copy()
    pc=nat.groupby(['island_id','wfam']).size().unstack(fill_value=0).reindex(geo.index,fill_value=0)
    shares=pc.div(pc.sum(axis=1).replace(0,np.nan),axis=0)
    for regime,h in geo.groupby('analysis_regime'):
        pool=nat[nat.island_id.isin(h.index)].drop_duplicates('acc')
        fs=pool.groupby('wfam').size().rename('pool_n')
        fr=pool.groupby('wfam')[['hydro','distance','af_fs','af_sfl','experimental_af_any','auto']].agg(['mean','count'])
        fr.columns=['_'.join(x) for x in fr.columns]
        fr=fr.join(fs).join(famfd,how='inner')
        for axis in ['hydro','distance','af_fs','af_sfl','experimental_af_any','auto']:
            fr.loc[fr[axis+'_count'].lt(5)|fr[axis+'_count'].div(fr.pool_n).lt(.2),axis+'_mean']=np.nan
        for fam in fr.index.intersection(shares.columns):
            z=h.copy();z['share']=shares.loc[z.index,fam]
            r=fit(z,'share',['li'],['la','ln']+PCS,category='l3')
            r=dict(regime=regime,family=fam,fd_species=int(fr.loc[fam,'fd_n']),fd_genera=int(fr.loc[fam,'fd_genera']),**r)
            family_effects.append(r)
            if r['status']=='fit':fr.loc[fam,'slope']=r['effects']['li']['beta']
        if 'slope' not in fr:continue
        fr['spatial_block']=fr.index;fr['logpool']=np.log1p(fr.pool_n)
        for name,terms in [('fd',['exposure','replacement']),('fd_dispersal',['exposure','replacement','hydro_mean'])]+[(af,['exposure','replacement','hydro_mean',af+'_mean']) for af in ['af_fs','af_sfl','experimental_af_any','auto']]:
            for subset in ['all','without_fabaceae']:
                g=fr if subset=='all' else fr[fr.index.str.casefold()!='fabaceae']
                r=fit(g,'slope',terms,['degree','logpool'],min_n=20,min_blocks=20)
                family_models.append(dict(regime=regime,panel=name,subset=subset,**r))
    for key,rows in [('profiles',profiles),('scalar',scalar),('tiered',tiered),('family_effects',family_effects),('family_models',family_models)]:
        (a.output/('B102_'+key+'.json')).write_text(json.dumps(rows,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
    out.update(profile_fits=sum(x['status']=='fit' for x in profiles),tier_fits=sum(x['status']=='fit' for x in tiered),family_fits=sum(x['status']=='fit' for x in family_models),fd_family_support=int(len(famfd)))
    (a.output/'B102_SUMMARY.json').write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
    print('B102_SUMMARY',json.dumps({k:out[k] for k in ['profile_fits','tier_fits','family_fits','fd_family_support']}),flush=True)
    for r in profiles:
        if r['panel']=='clear' and r['coverage']=='count':print('B102_PROFILE',json.dumps(r,default=str),flush=True)
    for r in scalar:
        if r['panel']=='clear' and r['coverage']=='count':print('B102_SCALAR',json.dumps(r,default=str),flush=True)
    for r in tiered:print('B102_TIER',json.dumps(r,default=str),flush=True)
    for r in family_models:print('B102_FAMILY',json.dumps(r,default=str),flush=True)

def multifit(h,Y,categories):
    n=len(h);g=h.spatial_block.nunique()
    base=dict(n=n,blocks=int(g))
    if n<30 or g<12:return dict(status='support_stop',**base)
    y=Y.to_numpy(float)
    if not np.isfinite(y).all():return dict(status='missing',**base)
    x=h[['li','la','ln']+PCS].astype(float);sd=x.std(ddof=0)
    if sd.li<1e-10:return dict(status='constant',**base)
    x=x.loc[:,sd>1e-10];x=(x-x.mean())/sd[x.columns]
    X=np.column_stack([np.ones(n),x,pd.get_dummies(h.l3,drop_first=True,dtype=float)])
    p=X.shape[1]
    if n-p<10 or np.linalg.matrix_rank(X)<p:return dict(status='rank_stop',**base)
    j=list(x.columns).index('li')+1
    B=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@B
    # Cluster sandwich for joint slope vector across cells; sum-to-one makes it singular.
    weights=np.linalg.inv(X.T@X)[j]@X.T
    s=np.array([weights[h.spatial_block.eq(k)]@e[h.spatial_block.eq(k)] for k in h.spatial_block.unique()])
    C=s.T@s*(g/(g-1))*((n-1)/(n-p))
    b=B[j];rank=np.linalg.matrix_rank(C,tol=max(np.linalg.norm(C,2)*1e-8,1e-14))
    if rank<1 or g<=rank:return dict(status='covariance_stop',**base)
    # Require slope in covariance span (no falsely precise contrasts from pseudoinverse).
    inv=np.linalg.pinv(C,rcond=1e-8)
    if np.linalg.norm(b-C@inv@b)>max(1e-7,np.linalg.norm(b)*1e-5):return dict(status='covariance_stop',**base)
    F=float(max(0,b@inv@b/rank));pval=float(fdist.sf(F,rank,g-1));crit=t.ppf(.975,g-1)
    se=np.sqrt(np.maximum(0,np.diag(C)))
    return dict(status='fit',**base,rank=int(rank),F=F,p=pval,tv_slope=float(.5*np.abs(b).sum()),
        cells={k:dict(beta=float(a),lo=float(a-crit*v),hi=float(a+crit*v)) for k,a,v in zip(categories,b,se)})

def test102():
    self_test()
    rng=np.random.default_rng(102);n=240;x=rng.normal(size=n)
    h=pd.DataFrame({'li':x,'la':rng.normal(size=n),'ln':rng.normal(size=n),'l3':np.repeat(['A','B'],n//2),'spatial_block':np.repeat(np.arange(24),10)})
    for k in PCS:h[k]=rng.normal(size=n)
    p=.5+.05*x+rng.normal(size=n)*.03
    Y=pd.DataFrame({'A':p,'B':1-p})
    r=multifit(h,Y,['A','B']);assert r['status']=='fit' and r['p']<.01 and r['cells']['A']['lo']>0
    assert np.isclose(r['cells']['A']['beta']+r['cells']['B']['beta'],0)
    # Balanced label null for four observations [A,A,B,B], choose two as native.
    import itertools
    rows=[]
    for a in itertools.combinations(range(4),2):
        b=set(range(4))-set(a);v=np.array([0,0,1,1]);rows.append(2*(v[list(a)].mean()-v[list(b)].mean())**2)
    assert np.isclose(np.mean(rows),4**2/(2*2*3)*.5)
    print('B102_SELF_TEST_PASS',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true')
    for k in ['native','geography','islands','dispersal','selfing','wcvp','fd','output','raz','floraveg','pc','crop','symmetry']:p.add_argument('--'+k,type=Path)
    a=p.parse_args()
    if a.self_test:test102()
    else:main(a)
