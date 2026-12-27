"""Species-level PGLS of standardized island isolation slopes; not causal mediation."""
import numpy as np
import pandas as pd
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import t, f as fdist

CORE=['E','R','ER']
SPEC=['FE','FR','FER']
def support(d):
    f=d.family.str.casefold().eq('fabaceae')
    return {'n':len(d),'fab_species':int(f.sum()),'other_species':int((~f).sum()),
            'fab_genera':int(d.loc[f,'genus'].nunique()),'other_genera':int(d.loc[~f,'genus'].nunique()),
            'other_families':int(d.loc[~f,'family'].nunique())}

def design(d, controls, scales=None, bilateral=False):
    # Fixed centering on common sample. Interactions are products of centered predictors.
    q=pd.DataFrame(index=d.index); scale={} if scales is None else scales
    def std(name,v):
        v=np.asarray(v,float)
        if scales is None:scale[name]=[float(v.mean()),float(v.std())]
        c,s=scale[name]
        if not np.isfinite(v).all() or s<1e-9:raise ValueError('constant_or_missing_'+name)
        q[name]=(v-c)/s
    std('E',d.exposure);std('R',d.replacement)
    q['ER']=q.E*q.R
    q['F']=d.family.str.casefold().eq('fabaceae').astype(float)
    for key in CORE:q['F'+key]=q.F*q[key]
    std('degree',np.log1p(d.degree))
    # Singleton fraction is an additional composition control if varying on this registered panel.
    if 'singleton' in controls:std('singleton',d.singleton)
    if not bilateral:q['sym']=d.symmetry.astype(float)
    if 'distance' in controls:std('distance',d.distance)
    if 'disp' in controls:
        # Four fixed categories, not a dispersal-distance surrogate.
        for x in ['Hydrochory','Zoochory','Anemochory']:
            q['disp_'+x]=d.disp.eq(x).astype(float)
    if 'disp_supported' in controls:
        for x in sorted(d.disp.unique())[1:]:
            q['disp_'+x]=d.disp.eq(x).astype(float)
    if 'assay' in controls:
        for x in sorted(d.assay.unique())[1:]:
            q['assay_'+x]=d.assay.eq(x).astype(float)
    if 'self' in controls:std('A',d.self_value);q['EA']=q.E*q.A;q['FA']=q.F*q.A
    q['intercept']=1.
    return q,scale

def pgls(y,X,C,lam):
    n,k=X.shape
    if n-k<8 or np.linalg.matrix_rank(X)<k:raise ValueError('rank_or_df')
    L=cholesky(lam*C+(1-lam)*np.eye(n),lower=True)
    A=solve_triangular(L,X,lower=True);b=solve_triangular(L,y,lower=True)
    if np.linalg.cond(A)>50:raise ValueError('ill_conditioned')
    beta=np.linalg.lstsq(A,b,rcond=None)[0];rss=float(np.sum((b-A@beta)**2));cov=np.linalg.inv(A.T@A)*rss/(n-k)
    return beta,cov,rss,n-k

def effects(fit,cols,levels):
    b,V,rss,df=fit;res={}
    def add(name,c):
        v=np.array([c.get(x,0.) for x in cols]); est=float(v@b);se=float(np.sqrt(max(0,v@V@v)));q=t.ppf(.975,df)
        res[name]={'beta':est,'ci95':[est-q*se,est+q*se]}
    for k in CORE:
        if k not in cols:continue
        if 'F'+k in cols:
            add('nonfab_'+k,{k:1});add('fab_'+k,{k:1,'F'+k:1});add('fab_minus_other_'+k,{'F'+k:1})
        else:add('common_'+k,{k:1})
    if 'A' in cols:
        if 'FA' in cols:
            add('nonfab_A',{'A':1});add('fab_A',{'A':1,'FA':1});add('fab_minus_other_A',{'FA':1})
        else:add('common_A',{'A':1})
    if 'EA' in cols:add('common_EA',{'EA':1})
    # Marginal effect of exposure (loss count) at replacement in overlapping support only.
    for level in levels:
        r=levels[level]
        if 'ER' not in cols:continue
        if 'FER' in cols:
            add('nonfab_E_at_'+level,{'E':1,'ER':r})
            add('fab_E_at_'+level,{'E':1,'ER':r,'FE':1,'FER':r})
            add('fab_minus_other_E_at_'+level,{'FE':1,'FER':r})
        else:add('common_E_at_'+level,{'E':1,'ER':r})
    return res

def evaluate(d,C,controls,block_scores=None,source_tables=None,bilateral=False,full_specific=True):
    sup=support(d);out={'support':sup,'status':'support_stop','controls':controls,'models':{}}
    if sup['n']<25 or sup['other_species']<12 or sup['other_genera']<6 or sup['other_families']<3:return out
    if not bilateral and d.symmetry.nunique()<2:return dict(out,reason='symmetry_invariant')
    if 'disp' in controls and (set(d.disp)!=set(['Hydrochory','Zoochory','Autochory','Anemochory']) or d.disp.value_counts().min()<2):return dict(out,reason='dispersal_class_support')
    if 'disp_supported' in controls and (d.disp.nunique()<2 or d.disp.value_counts().min()<2):
        return dict(out,reason='supported_dispersal_class_variation')
    if 'assay' in controls and (d.assay.nunique()<2 or d.assay.value_counts().min()<2):return dict(out,reason='mixed_assay_support')
    if 'self' in controls:
        if d.self_value.nunique()<2 or (d.self_value.nunique()==2 and d.self_value.value_counts().min()<3):return dict(out,reason='selfing_support')
    try:q,scales=design(d,controls,bilateral=bilateral)
    except ValueError as e:return dict(out,reason=str(e))
    C=np.asarray(C,float);y=d.score.to_numpy(float)
    f=q.F.eq(1);same_ranges={}
    for k in ['E','R']:
        a=q.loc[f,k];b=q.loc[~f,k]
        if len(a) and len(b):same_ranges[k]=[float(max(a.min(),b.min())),float(min(a.max(),b.max()))]
    levels={}
    if 'R' in same_ranges and same_ranges['R'][0]<same_ranges['R'][1]:
        lo,hi=same_ranges['R'];levels={'overlap_low':lo+.25*(hi-lo),'overlap_high':lo+.75*(hi-lo)}
    out.update(scales=scales,overlap_standardized=same_ranges,correlation=float(q.E.corr(q.R)),status='evaluated')
    base=['intercept','F','degree']+([] if bilateral else ['sym'])
    if 'singleton' in controls:base+=['singleton']
    if 'distance' in controls:base+=['distance']
    if 'disp' in controls:base+=['disp_Hydrochory','disp_Zoochory','disp_Anemochory']
    if 'disp_supported' in controls:base+=['disp_'+x for x in sorted(d.disp.unique())[1:]]
    if 'assay' in controls:base+=['assay_'+x for x in sorted(d.assay.unique())[1:]]
    if 'self' in controls:base+=['A']
    designs={'controls':base,'exposure':base+['E'],'replacement':base+['R'],
             'additive':base+['E','R'],'common':base+CORE}
    if 'self' in controls:designs['common_two_buffers']=base+CORE+['EA']
    # Interactions tested directly on the same taxa/scale, not significance-vs-nonsignificance.
    specific_ok=(sup['fab_species']>=12 and sup['fab_genera']>=5 and
                  all(q.loc[g,['E','R']].std().min()>1e-8 for g in [f,~f]) and
                  all(v[0]<v[1] for v in same_ranges.values()) and
                  ('self' not in controls or all(d.loc[g,'self_value'].nunique()>=2 for g in [f,~f])))
    if specific_ok and full_specific:
        designs['specific_additive']=base+['E','R','FE','FR']
        designs['specific_E_only']=base+['E','R','FE']
        designs['specific_R_only']=base+['E','R','FR']
        designs['specific']=base+CORE+SPEC
        if 'self' in controls:
            designs['specific_two_buffers']=base+CORE+SPEC+['EA']
            # Robustness: Fabaceae and other families can have different selfing
            # slopes. Compare E and R conditionally on the same FA baseline.
            bfa=base+['FA']
            designs['FA_controls']=bfa
            designs['FA_exposure']=bfa+['E']
            designs['FA_replacement']=bfa+['R']
            designs['FA_additive']=bfa+['E','R']
            designs['FA_specific_E_only']=bfa+['E','R','FE']
            designs['FA_specific_R_only']=bfa+['E','R','FR']
            designs['FA_specific_additive']=bfa+['E','R','FE','FR']
    else:out['specific_stop']='group_or_overlap_support'
    def fit(cols,ix=None,y0=None,q0=None,lam=.5):
        if ix is None:ix=np.ones(len(d),bool)
        x=q if q0 is None else q0
        return pgls((y if y0 is None else y0)[ix],x[cols].to_numpy(float)[ix],C[np.ix_(ix,ix)],lam)
    full_fits={}
    for name,cols in designs.items():
        if f.all() or not f.any():cols=[k for k in cols if k!='F']
        try:
            m={str(l):effects(fit(cols,lam=l),cols,levels) for l in [0,.5,.9]}
            full_fits[name]=(cols,fit(cols))
        except (ValueError,np.linalg.LinAlgError) as e:
            out['models'][name]={'status':'rank_or_df_stop','reason':str(e)};continue
        out['models'][name]={'status':'fit','coefficients':m,'columns':cols}
        if name not in ['additive','common','specific_additive','specific','common_two_buffers','specific_two_buffers','FA_additive','FA_specific_additive']:continue
        focus=list(m['0.5'])
        for tag,groups in [('genus',d.genus),('other_family',d.family.where(~f,'__FAB__'))]:
            collected=[]
            for group in sorted(groups.unique()):
                if group=='__FAB__':continue
                try:collected.append(effects(fit(cols,groups.ne(group).to_numpy()),cols,levels))
                except (ValueError,np.linalg.LinAlgError):continue
            out['models'][name][tag+'_loo']={'valid':len(collected),'total':int(groups.nunique()-(tag=='other_family' and f.any())),
                 'ranges':{k:[min(x[k]['beta'] for x in collected),max(x[k]['beta'] for x in collected)] for k in focus} if collected else {}}
        for tag,items in [('spatial_block',block_scores or {}),('fd_source',source_tables or {})]:
            vals=[]
            for key,v in items.items():
                try:
                    if tag=='spatial_block':
                        if not np.isfinite(v).all():continue
                        z=fit(cols,y0=v)
                    else:
                        if not d.index.isin(v.index).all():continue
                        v=v.reindex(d.index)
                        if not (v.webs.ge(2)&v.sources.ge(1)).all():continue
                        dt=d.copy()
                        for field in ['exposure','replacement','degree','singleton']:dt[field]=v[field]
                        q0,_=design(dt,controls,scales=scales,bilateral=bilateral);z=fit(cols,q0=q0)
                    vals.append(effects(z,cols,levels))
                except (ValueError,np.linalg.LinAlgError):continue
            loo={'valid':len(vals),'total':len(items),'ranges':{k:[min(x[k]['beta'] for x in vals),max(x[k]['beta'] for x in vals)] for k in focus} if vals else {}}
            if len(vals)==len(items) and len(vals)>1:
                n=len(vals);loo['jackknife_ci95']={}
                for k in focus:
                    v=np.array([a[k]['beta'] for a in vals]);se=np.sqrt((n-1)/n*np.sum((v-v.mean())**2));b=m['0.5'][k]['beta'];qv=t.ppf(.975,n-1)
                    loo['jackknife_ci95'][k]=[float(b-qv*se),float(b+qv*se)]
            out['models'][name][tag+'_loo']=loo
    # Nested GLS tests at fixed lambda on identical supports (exploratory).
    comparisons=[('controls','additive'),('exposure','additive'),('replacement','additive'),
                 ('exposure','common'),('replacement','common'),('additive','common'),
                 ('additive','specific_additive'),('specific_E_only','specific_additive'),
                 ('specific_R_only','specific_additive'),('common','specific'),
                 ('specific_additive','specific'),('common','common_two_buffers'),
                 ('common_two_buffers','specific_two_buffers'),('specific','specific_two_buffers'),
                 ('FA_controls','FA_additive'),('FA_exposure','FA_additive'),
                 ('FA_replacement','FA_additive'),('FA_additive','FA_specific_additive'),
                 ('FA_specific_E_only','FA_specific_additive'),('FA_specific_R_only','FA_specific_additive'),
                 ('specific_additive','FA_specific_additive'),('additive','FA_additive')]
    for small,big in comparisons:
        if small not in full_fits or big not in full_fits:continue
        a,fa=full_fits[small];b,fb=full_fits[big];k=len(b)-len(a)
        if k<=0 or fb[2]<=0:continue
        stat=max(0,(fa[2]-fb[2])/k)/(fb[2]/fb[3]);out.setdefault('nested_tests',{})[small+'__'+big]={'F':float(stat),'df':[k,fb[3]],'p_nominal':float(fdist.sf(stat,k,fb[3]))}
    # Pairwise held-genus comparison: same valid folds for each estimand.
    # Requiring every optional model to fit a fold unnecessarily discards
    # valid additive exposure/replacement comparisons.
    errs={k:{} for k in full_fits};groups=sorted(d.genus.unique())
    for group in groups:
        train=d.genus.ne(group).to_numpy()
        for name,(cols,_) in full_fits.items():
            try:errs[name][group]=float(np.mean((y[~train]-q[cols].to_numpy()[~train]@fit(cols,train)[0])**2))
            except (ValueError,np.linalg.LinAlgError):continue
    common=set.intersection(*(set(v) for v in errs.values())) if errs else set()
    out['held_genus_cv']={'valid':len(common),'total':len(groups),
        'mean_mse':{k:float(np.mean([v[g] for g in common])) for k,v in errs.items()} if common else {}}
    pairwise={}
    for small,big in comparisons:
        if small not in errs or big not in errs:continue
        valid=set(errs[small])&set(errs[big]);n=len(valid)
        if not n:
            pairwise[small+'__'+big]={'valid':0,'total':len(groups)};continue
        mse0=float(np.mean([errs[small][g] for g in valid]));mse1=float(np.mean([errs[big][g] for g in valid]))
        pairwise[small+'__'+big]={'valid':n,'total':len(groups),'reduced_mse':mse0,'full_mse':mse1,
          'mse_reduction':mse0-mse1,'relative_reduction':(mse0-mse1)/mse0 if mse0>0 else None}
    out['held_genus_pairwise']=pairwise
    # Within-family sensitivity: fixed family intercepts, not a prediction model.
    # All taxa retained; a singleton family contributes no within-family signal.
    fam=pd.get_dummies(d.family.astype(str),prefix='family',drop_first=True,dtype=float)
    qq=pd.concat([q,fam],axis=1)
    b0=[k for k in base if k!='F']+list(fam.columns)
    out['within_family']={}
    for name,cols in [('additive',b0+['E','R']),('interaction',b0+CORE)]:
        try:
            f0=fit(cols,q0=qq);out['within_family'][name]={'status':'fit','coefficients':effects(f0,cols,levels),
                'family_levels':int(d.family.nunique()),'df':f0[3]}
        except (ValueError,np.linalg.LinAlgError) as e:out['within_family'][name]={'status':'rank_or_df_stop','reason':str(e)}
    return out

def self_test():
    rng=np.random.default_rng(100);n=160
    d=pd.DataFrame(dict(exposure=rng.normal(size=n),replacement=rng.uniform(size=n),degree=rng.integers(2,20,n),singleton=0.,
      family=['Fabaceae' if i<60 else 'F'+str(i%5) for i in range(n)],genus=['G'+str(i//2) for i in range(n)],
      symmetry=rng.integers(0,2,n),distance=rng.integers(1,7,n),self_value=rng.integers(0,2,n)))
    q,_=design(d,['distance','self']);d['score']=-.2*q.E+.1*q.R+.3*q.ER-.4*q.FE+.2*q.FR+.4*q.FER+.1*q.EA+rng.normal(0,.02,n)
    z=evaluate(d,np.eye(n),['distance','self'])
    a=z['models']['specific_two_buffers']['coefficients']['0.5']
    assert abs(a['fab_minus_other_E']['beta']+.4)<.04 and abs(a['fab_minus_other_ER']['beta']-.4)<.04
    assert abs(a['nonfab_ER']['beta']-.3)<.04 and abs(a['common_EA']['beta']-.1)<.04
    assert evaluate(d.iloc[:10],np.eye(10),['distance'])['status']=='support_stop'
    assert z['held_genus_cv']['valid']>0
    assert z['nested_tests']['exposure__additive']['p_nominal']<.05
    assert z['nested_tests']['replacement__additive']['p_nominal']<.05
    assert z['held_genus_pairwise']['replacement__additive']['valid']>0
    assert z['within_family']['additive']['status']=='fit'
    d['disp']=np.where(np.arange(n)%2,'Zoochory','Anemochory')
    assert evaluate(d,np.eye(n),['disp'])['status']=='support_stop'
    assert evaluate(d,np.eye(n),['disp_supported','self'])['models']['additive']['status']=='fit'
    d['assay']=np.where(np.arange(n)%3,'FS','SFL')
    assert evaluate(d,np.eye(n),['distance','self','assay'])['models']['additive']['status']=='fit'
    # Distinct selfing slopes must not be absorbed into family-specific E or R.
    q,_=design(d,['distance','self'])
    d['score']=-.2*q.E+.15*q.R+.5*q.FA-.3*q.FR+rng.normal(0,.02,n)
    zz=evaluate(d,np.eye(n),['distance','self'])
    est=zz['models']['FA_specific_additive']['coefficients']['0.5']
    assert abs(est['fab_minus_other_A']['beta']-.5)<.04
    assert abs(est['fab_minus_other_R']['beta']+.3)<.04
    assert abs(est['fab_minus_other_E']['beta'])<.04
    assert zz['nested_tests']['FA_replacement__FA_additive']['p_nominal']<.05
    print('INTEGRATION_MODEL_TEST_PASS')
if __name__=='__main__':self_test()
