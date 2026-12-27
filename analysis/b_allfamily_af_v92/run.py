import argparse, importlib.util, json, re, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadr
from Bio import Phylo
from scipy.stats import t
p67=Path(__file__).resolve().parents[1]/'b_legume_taxonomy_v67'/'run.py'
spec=importlib.util.spec_from_file_location('v67',p67);v67=importlib.util.module_from_spec(spec);spec.loader.exec_module(v67)
v66=v67.v66;v65=v66.v65

def stage1(g,obs):
    # LPM recording probability in a regional recorded species pool.
    x=g[['li','la','ln']+v65.PCS].to_numpy(float)
    z=np.column_stack([np.ones(len(g)),x,pd.get_dummies(g.l3,drop_first=True,dtype=float)])
    y=np.asarray(obs,float)
    if len(g)<20 or y.sum()<3 or (1-y).sum()<10 or g.loc[y==1,'spatial_block'].nunique()<2:return np.nan
    base=z[:,[0,*range(2,z.shape[1])]]
    r=z[:,1]-base@np.linalg.lstsq(base,z[:,1],rcond=None)[0]
    if r@r<1e-8:return np.nan
    return float(r@y/(r@r))

def design(d,metric,controls):
    x=d[[metric]+(['nbee'] if controls else [])].copy()
    if controls:x['nbee']=np.log1p(x.nbee)
    if 'disp' in controls:
        x=x.join(pd.get_dummies(d.disp,prefix='mode',drop_first=True,dtype=float))
    if 'dist' in controls:x['distance']=d.distance
    if 'self' in controls or 'af' in controls:x['self']=d.self_value
    if 'exposure' in controls:x['exposure']=d.large_exposure
    if 'assay' in controls:x=x.join(pd.get_dummies(d.assay_type,prefix='assay',drop_first=True,dtype=float))
    if 'protocol' in controls and d.koch_only.nunique()>1:x['protocol']=d.koch_only
    if 'unit' in controls and d.plant_unit.nunique()>1:x['unit']=d.plant_unit
    if 'fam' in controls:x=x.join(pd.get_dummies(d.family,prefix='family',drop_first=True,dtype=float))
    sd=x.std(ddof=0)
    if sd.le(1e-10).any() or (not np.isfinite(sd).all()):return None
    z=(x-x.mean())/sd
    if 'exposure_moderation' in controls and 'af' in controls:z['exposure_by_af']=z['exposure']*z['self']
    if 'moderation' in controls:z['red_by_af']=z[metric]*z['self']
    return v66.design(*z.to_numpy().T)


def double_buffer_decision(d,X,C,y,af_i):
    """Same-sample additive/interaction comparison and outcome-SD TOST.
    Fixed margins are exploratory and not calibrated to field demographic effect.
    """
    sdy=float(np.std(y,ddof=0))
    if not np.isfinite(sdy) or sdy<=1e-12:return {'status':'constant_outcome'}
    A=X[:,:-1];nn=len(y)
    qred=np.quantile(X[:,1],[.25,.75]);qaf=np.quantile(X[:,af_i],[.25,.75])
    def contrast(f,c):
        beta=float(c@f['b']);se=float(np.sqrt(max(0.,c@f['V']@c)))
        q=t.ppf(.975,f['df'])
        return {'beta_SD':beta/sdy,'ci95_SD':[(beta-q*se)/sdy,(beta+q*se)/sdy]}
    def aicc(f,Z):
        k=Z.shape[1]+1
        e=np.linalg.solve(f['L'],y-Z@f['b']);rss=float(e@e)
        if nn<=k+1:return None
        return float(nn*np.log(max(rss/nn,1e-20))+2*np.log(np.diag(f['L'])).sum()+2*k+2*k*(k+1)/(nn-k-1))
    models={};states=[]
    for lam in [0.,.5,.9]:
        m=v66.pgls(y,X,C,lam);a=v66.pgls(y,A,C,lam)
        it=float(m['b'][-1]/sdy);se=float(np.sqrt(max(0.,m['V'][-1,-1]))/sdy)
        ci90=[it-t.ppf(.95,m['df'])*se,it+t.ppf(.95,m['df'])*se]
        ci95=[float(m['lo'][-1]/sdy),float(m['hi'][-1]/sdy)]
        sl={}
        for term,i,qs in [('FD',1,qaf),('AF',af_i,qred)]:
            for lab,z in zip(['low_other','high_other'],qs):
                c=np.zeros(X.shape[1]);c[i]=1.;c[-1]=z
                sl[term+'_'+lab]=contrast(m,c)
        addmain={}
        for lab,i in [('FD',1),('AF',af_i)]:
            c=np.zeros(A.shape[1]);c[i]=1;addmain[lab]=contrast(a,c)
        positive=all(z['ci95_SD'][0]>0 for z in addmain.values())
        lowpositive=all(sl[k]['ci95_SD'][0]>0 for k in ['FD_low_other','AF_low_other'])
        equiv={str(margin):bool(ci90[0]>-margin and ci90[1]<margin) for margin in [.1,.2,.3]}
        state='inconclusive'
        if ci95[1]<0 and lowpositive:state='compensation_supported'
        elif ci95[0]>0 and lowpositive:state='complementarity_supported'
        elif positive and equiv['0.2']:state='additive_supported_within_margin'
        ia=aicc(m,X);aa=aicc(a,A)
        models[str(lam)]={'classification':state,'interaction_SD':it,'ci90_SD':ci90,'ci95_SD':ci95,
            'equivalence_TOST':equiv,'slopes':sl,'additive_effects':addmain,'delta_AICc_interaction_minus_additive':ia-aa if ia is not None and aa is not None else None}
        states.append(state)
    # Marginal genus-held-out prediction; same fixed designs and outcome.
    # Avoid conditional prediction from related held-out species.
    errors=[]
    for g in sorted(d.genus.unique()):
        keep=d.genus.ne(g).to_numpy()
        if keep.sum()<=X.shape[1] or np.linalg.matrix_rank(X[keep])!=X.shape[1]:continue
        c=C[np.ix_(keep,keep)]
        fa=v66.pgls(y[keep],A[keep],c,.5);fm=v66.pgls(y[keep],X[keep],c,.5)
        errors.append([float(np.mean((y[~keep]-A[~keep]@fa['b'])**2)),float(np.mean((y[~keep]-X[~keep]@fm['b'])**2))])
    cv=np.sqrt(np.mean(errors,axis=0))/sdy if errors else None
    return {'status':'fit','classification_all_lambda':states[0] if len(set(states))==1 else 'lambda_sensitive','models':models,
        'genus_prediction':{'folds':len(errors),'total':int(d.genus.nunique()),'rmse_SD_additive_interaction':cv.tolist() if cv is not None else None},
        'primary_equivalence_margin_SD':.2,'note':'AF slopes at mean exposure when exposure-by-AF included; associational; classification requires confidence intervals, not merely non-significance'}

def fit(d,C,metric,controls,ys,bee_null=None):
    n=len(d);g=d.genus.nunique();X=design(d,metric,controls)
    if 'af' in controls and (n<20 or g<10):return dict(status='insufficient_measured_AF_support',species=n,genera=g,families=int(d.family.nunique()))
    if n<12 or g<6:return dict(status='insufficient_taxa',species=n,genera=g)
    if 'disp' in controls and (d.disp.nunique()<2 or d.disp.value_counts().min()<2):return dict(status='dispersal_balance',species=n,genera=g)
    if 'dist' in controls and d.distance.nunique()<2:return dict(status='distance_balance',species=n,genera=g)
    if 'af' in controls and d.self_value.nunique()<4:return dict(status='continuous_af_balance',species=n,genera=g)
    if 'self' in controls and (d.self_value.nunique()<2 or d.self_value.value_counts().min()<3):return dict(status='selfing_balance',species=n,genera=g)
    if X is None or n-X.shape[1]<8 or np.linalg.matrix_rank(X)<X.shape[1] or np.linalg.cond(X)>30:return dict(status='rank_or_df',species=n,genera=g)
    out=dict(status='fit',species=n,genera=g,models={})
    if 'assay' in controls:out['assay_counts']={str(k):int(v) for k,v in d.assay_type.value_counts().items()}
    for l in [0,.5,.9]:
        f=v66.pgls(ys,X,C,l);out['models'][str(l)]={'beta':float(f['b'][1]),'ci95':[float(f['lo'][1]),float(f['hi'][1])]}
    if 'moderation' in controls:
        for l in [0,.5,.9]:
            f0=v66.pgls(ys,X,C,l);out['models'][str(l)]['red_by_af']={'beta':float(f0['b'][-1]),'ci95':[float(f0['lo'][-1]),float(f0['hi'][-1])]}
    f=v66.pgls(ys,X,C,.5)
    if 'af' in controls:
        # AF coefficient position before optional protocol/unit and moderation.
        af_i=3+('dist' in controls)+((d.disp.nunique()-1) if 'disp' in controls else 0)
        for l in [0,.5,.9]:
            ff=v66.pgls(ys,X,C,l);out['models'][str(l)]['af_main']={'beta':float(ff['b'][af_i]),'ci95':[float(ff['lo'][af_i]),float(ff['hi'][af_i])]}
        if 'exposure' in controls:
            for l in [0,.5,.9]:
                ff=v66.pgls(ys,X,C,l);out['models'][str(l)]['exposure_main']={'beta':float(ff['b'][af_i+1]),'ci95':[float(ff['lo'][af_i+1]),float(ff['hi'][af_i+1])]}
                if 'exposure_moderation' in controls:
                    i=-2 if 'moderation' in controls else -1
                    out['models'][str(l)]['exposure_by_af']={'beta':float(ff['b'][i]),'ci95':[float(ff['lo'][i]),float(ff['hi'][i])]}
        if 'moderation' in controls:
            out['double_buffer_decision']=double_buffer_decision(d,X,C,ys,af_i)
            # Contrasts at observed low/high AF quantiles, in the common standardized scale.
            sd=d.self_value.std(ddof=0); mu=d.self_value.mean()
            out['simple_slopes']={}
            for name,quant in [('low',.25),('high',.75)]:
                raw=float(d.self_value.quantile(quant));z=(raw-mu)/sd
                c=np.zeros(X.shape[1]);c[1]=1.;c[-1]=z
                b=float(c@f['b']);se=float(np.sqrt(max(0.,c@f['V']@c)))
                out['simple_slopes'][name]={'AF':raw,'beta':b,'ci95':[float(b-t.ppf(.975,f['df'])*se),float(b+t.ppf(.975,f['df'])*se)]}
            additive=design(d,metric,[k for k in controls if k!='moderation'])
            fa=v66.pgls(ys,additive,C,.5)
            out['same_sample_additive']={'red':{'beta':float(fa['b'][1]),'ci95':[float(fa['lo'][1]),float(fa['hi'][1])]},'af':{'beta':float(fa['b'][af_i]),'ci95':[float(fa['lo'][af_i]),float(fa['hi'][af_i])]}}
            if bee_null is not None and 'assay' in controls:
                # Both the FD predictor and its interaction must be replaced in the
                # visitor phylogenetic null; keep AF and all other controls fixed.
                nullbetas=[]
                for col in bee_null.T:
                    nz=(col-d.red.mean())/d.red.std(ddof=0)
                    Z=X.copy();Z[:,1]=nz;Z[:,-1]=nz*X[:,af_i]
                    if np.isfinite(Z).all() and np.linalg.matrix_rank(Z)==Z.shape[1]:
                        nullbetas.append(float(v66.pgls(ys,Z,C,.5)['b'][-1]))
                out['moderation_bee_null_valid']=len(nullbetas)
                out['moderation_bee_null_p']=float((1+np.sum(np.abs(nullbetas)>=abs(f['b'][-1])))/(1+len(nullbetas))) if len(nullbetas)==bee_null.shape[1] and len(nullbetas)>0 else None
        reduced=design(d,metric,[k for k in controls if k not in ['af','protocol','unit','moderation']])
        if reduced is not None and np.linalg.matrix_rank(reduced)==reduced.shape[1]:
            z=v66.pgls(ys,reduced,C,.5);out['same_sample_dispersal_adjusted_no_AF']={'beta':float(z['b'][1]),'ci95':[float(z['lo'][1]),float(z['hi'][1])]}
        out['AF_distinct_values']=int(d.self_value.nunique())
        out['AF_range']=[float(d.self_value.min()),float(d.self_value.max())]
        if 'protocol' in controls:out['supplemented_only_species']=int(d.koch_only.sum())
    base=v66.pgls(ys,X[:,:2],C,.5);out['same_sample_unadjusted']={'beta':float(base['b'][1]),'ci95':[float(base['lo'][1]),float(base['hi'][1])]}
    loo=[];loo_mod=[]
    for a in sorted(d.genus.unique()):
        m=d.genus.ne(a).to_numpy()
        if m.sum()<=X.shape[1] or np.linalg.matrix_rank(X[m])!=X.shape[1]:continue
        ff=v66.pgls(ys[m],X[m],C[np.ix_(m,m)],.5)
        loo.append(float(ff['b'][1]))
        if 'moderation' in controls:loo_mod.append(float(ff['b'][-1]))
    out['genus_loo_n']=len(loo);out['genus_loo_range']=[min(loo),max(loo)] if loo else None
    if loo_mod:
        out['moderation_genus_loo_range']=[min(loo_mod),max(loo_mod)]
        if len(loo_mod)==g:
            z=np.array(loo_mod);se=float(np.sqrt((g-1)/g*np.sum((z-z.mean())**2)))
            out['moderation_genus_jackknife_ci95']=[float(f['b'][-1]-t.ppf(.975,g-1)*se),float(f['b'][-1]+t.ppf(.975,g-1)*se)]
    if len(loo)==g:
        z=np.array(loo);se=float(np.sqrt((g-1)/g*np.sum((z-z.mean())**2)))
        out['genus_jackknife_ci95']=[float(f['b'][1]-t.ppf(.975,g-1)*se),float(f['b'][1]+t.ppf(.975,g-1)*se)]
    if bee_null is not None and metric=='red' and 'moderation' not in controls:
        # Keep observed scale, controls and same taxa under the phylogenetic size null.
        Xw=np.linalg.solve(f['L'],X);yw=np.linalg.solve(f['L'],ys)
        base=Xw[:,[0,*range(2,X.shape[1])]]
        ry=yw-base@np.linalg.lstsq(base,yw,rcond=None)[0]
        nz=(bee_null-d.red.mean())/d.red.std(ddof=0)
        nw=np.linalg.solve(f['L'],nz)
        rn=nw-base@np.linalg.lstsq(base,nw,rcond=None)[0]
        den=(rn*rn).sum(0);valid=den>1e-9
        co=(rn[:,valid].T@ry)/den[valid]
        out['bee_null_valid']=int(valid.sum());out['bee_null_p']=float((1+np.sum(np.abs(co)>=abs(f['b'][1])))/(1+len(co))) if len(co)==bee_null.shape[1] else None
    return out

def v87_source_traits(a,mapping):
    values={};audit={}
    if not a.raz.exists():
        import io,zipfile,requests
        try:
            z=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5095580/supplementaryFiles',timeout=(15,90));z.raise_for_status()
            b=zipfile.ZipFile(io.BytesIO(z.content)).read('ncomms13313-s2.xlsx')
            if hashlib.sha256(b).hexdigest()=='cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0':a.raz.write_bytes(b)
        except Exception as e:audit['raz_fallback']={'status':'unavailable','error':str(e)[:200]}
    if a.raz.exists():
        digest=hashlib.sha256(a.raz.read_bytes()).hexdigest()
        assert digest=='cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0'
        r=pd.read_excel(a.raz,sheet_name='Razanajatovo_etal_data')
        assert len(r)==1890
        r['acc']=v67.norm(r.Species.astype(str).str.replace('_',' ',regex=False)).map(mapping)
        for k,col in [('af_fs','Autofertility_index_FS'),('af_sfl','Autofertility_index_SFL')]:
            r['v']=pd.to_numeric(r[col],errors='coerce')
            q=r[r.acc.notna()&r.v.ge(0)&np.isfinite(r.v)]
            # Equal study weight, then median. Do not convert ratio to binary or mix assay endpoints.
            q=q.groupby(['acc','Data_source'],dropna=False).v.median().groupby('acc').median()
            values[k]=q;audit[k]={'species':len(q),'source_sha256':digest,'endpoint':col}
    else:audit['raz']={'status':'download_unavailable'}
    if a.floraveg.exists():
        digest=hashlib.sha256(a.floraveg.read_bytes()).hexdigest()
        # Verified exact header from run 51940839052; never mix natural 1-6 and anthropogenic 7.
        assert digest=='738d29a998e14eaf9bf19c5a8d92fbdcd7ba1aa36b1baf4893881faf2105955c'
        sh='Final';col='Taxon';dc='Dispersal distance class (1-6)'
        x=pd.read_excel(a.floraveg,sheet_name=sh,header=0,usecols=[col,dc])
        z=pd.DataFrame({'acc':v67.norm(x[col]).map(mapping),'v':pd.to_numeric(x[dc],errors='coerce')})
        # Conservative: exact integer 1-6 only; subcodes such as 4.1 are left missing.
        n_raw=int(z.v.notna().sum())
        fractional=int((z.v.notna()&~z.v.isin(range(1,7))).sum())
        z=z[z.v.isin(range(1,7))&z.acc.notna()].drop_duplicates()
        q=z[~z.acc.duplicated(keep=False)].set_index('acc').v
        assert len(q)>1000
        values['distance']=q
        audit['distance']={'species':len(q),'source_sha256':digest,'sheet':sh,'name_column':col,'distance_column':dc,'raw_numeric_rows':n_raw,'noninteger_or_out_of_range_rows_excluded':fractional,'classes':q.value_counts().to_dict()}

    else:audit['distance']={'status':'download_unavailable'}
    if a.pc.exists():
        digest=hashlib.sha256(a.pc.read_bytes()).hexdigest()
        assert digest=='38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a'
        pc=pd.read_csv(a.pc,encoding='latin1',low_memory=False)
        assert len(pc)==1528
        pc['acc']=v67.norm(pc['genus.species'].astype(str).str.replace('_',' ',regex=False)).map(mapping)
        pc['v']=pd.to_numeric(pc['pc.comb.r'],errors='coerce')
        q=pc[pc.acc.notna()&pc.v.between(0,1)&pc.study.notna()].groupby(['acc','study']).v.median().groupby('acc').median()
        values['pc']=q;audit['pc']={'species':len(q),'source_sha256':digest,'endpoint':'reported PC, exclusion vs open; different from AF'}
    else:audit['pc']={'status':'download_unavailable'}
    # Independent published post-2015 bagging experiments, as treatment means.
    # Preserve the reproductive unit; do not interpret seed/capsule or seed/fruit as seeds/flower.
    # All denominators are OPEN supplemented, not strict AF.
    tab=pd.DataFrame([
      ('Anthriscus sylvestris',37.4,9.69,'flower','10.1002/ece3.6884','Table 3'),
      ('Dactylorhiza maculata',235.,0.,'flower','10.1002/ece3.6884','Table 3'),
      ('Dianthus superbus',17.7,1.93,'flower','10.1002/ece3.6884','Table 3'),
      ('Geranium sylvaticum',.273,0.,'flower','10.1002/ece3.6884','Table 3'),
      ('Menyanthes trifoliata',3.98,.73,'flower','10.1002/ece3.6884','Table 3'),
      ('Ranunculus acris',11.2,.414,'flower','10.1002/ece3.6884','Table 3'),
      ('Silene suecica',36.,3.22,'flower','10.1002/ece3.6884','Table 3'),
      ('Vaccinium vitis-idaea',1.19,0.,'flower','10.1002/ece3.6884','Table 3'),
      ('Campanula serrata',70.83,0.,'flower','10.1093/aobpla/ply068','Table 1'),
      ('Cirsium erisithales',41.75,12.2,'flower','10.1093/aobpla/ply068','Table 1'),
      ('Dianthus carthusianorum',37.5,14.83,'plant','10.1093/aobpla/ply068','Table 1'),
      ('Helianthemum nummularium',13.5,4.1,'plant','10.1093/aobpla/ply068','Table 1'),
      ('Hypericum perforatum',153.5,24.62,'plant','10.1093/aobpla/ply068','Table 1'),
      ('Lotus corniculatus',2.67,0.,'fruit','10.1093/aobpla/ply068','Table 1'),
      ('Scabiosa columbaria',45.44,41.67,'flower','10.1093/aobpla/ply068','Table 1'),
      ('Sonchus arvensis',68.5,16.4,'plant','10.1093/aobpla/ply068','Table 1'),
      ('Trollius europaeus',165.,0.,'flower','10.1093/aobpla/ply068','Table 1'),
      ('Dianthus carthusianorum',28.78,3.80,'capsule','10.1002/ece3.8501','Appendix 2'),
      ('Scabiosa ochroleuca',28.61,3.98,'head','10.1002/ece3.8501','Appendix 2')],
      columns=['name','supplement','bagged','unit','doi','locator'])
    tab['acc']=v67.norm(tab.name).map(mapping)
    tab['ratio']=tab.bagged/tab.supplement
    assert (tab.supplement>0).all() and (tab.bagged>=0).all()
    # Unit-specific aggregation at species level, equal study weight.
    x=tab[tab.acc.notna()]
    for unit in ['flower','plant','fruit','capsule','head']:
        v=x[x.unit.eq(unit)].groupby(['acc','doi']).ratio.median().groupby('acc').median()
        values['extra_'+unit]=v
    km=values['extra_flower']
    strict=values.get('af_sfl',pd.Series(dtype=float))
    values['koch_seed']=km # legacy coverage key; expanded to both flower-based post-2015 sources
    values['af_seed_extended']=strict.combine_first(km)
    values['koch_only']=pd.Series(values['af_seed_extended'].index.isin(km.index.difference(strict.index)).astype(float),index=values['af_seed_extended'].index)
    # Total seed output relative to supplementation, flower and whole plant only.
    # Keep conditional seeds per fruit/capsule/head as separate coverage; not merged.
    whole=values['extra_plant']
    values['open_supp_total']=km.combine_first(whole)
    values['plant_unit']=pd.Series(values['open_supp_total'].index.isin(whole.index.difference(km.index)).astype(float),index=values['open_supp_total'].index)
    audit['targeted_experimental']={'rows':len(tab),'mapped_species':int(x.acc.nunique()),'sources':tab.groupby(['doi','unit']).size().to_dict().__str__(),'unmapped':tab.loc[tab.acc.isna(),'name'].tolist(),'records':tab.drop(columns=['acc']).to_dict('records')}
    audit['seed_extended']={'species':len(values['af_seed_extended']),'new_to_strict':len(km.index.difference(strict.index)),'rule':'strict AF preserved; post-2015 flower-level B/S fills only missing species; include protocol indicator when both present; sensitivity only'}
    return values,audit

def v88_source_traits(a,mapping):
    values,audit=v87_source_traits(a,mapping)
    # Bartos et al 2020 DOI 10.1111/plb.13049 Table 2, p125.
    # A = unmanipulated in mesh cages before flowering; G = hand geitonogamy;
    # O = hand outcross from another population. Means include zero seed output.
    # Only target FD taxa transcribed; no flowerhead rows or unverified synonyms.
    tab=pd.DataFrame([
      ('Campanula patula',1.5,46.33,209.17,False),
      ('Hypericum maculatum',2.22,65.73,237.,False),
      ('Lysimachia vulgaris',2.92,9.92,38.5,False),
      ('Potentilla erecta',.08,.92,6.75,False),
      ('Ranunculus acris',.64,1.27,17.55,True),
      ('Trifolium pratense',.1,.09,.82,False),
      ('Veronica chamaedrys',0.,.64,10.46,False),
      ('Ajuga reptans',0.,3.,3.5,False),
      ('Glechoma hederacea',0.,3.58,3.17,False),
      ('Lychnis flos-cuculi',2.08,82.08,99.46,False),
      ('Stellaria graminea',0.,2.4,3.3,False),
      ('Filipendula ulmaria',3.64,4.64,5.,False),
      ('Trifolium repens',2.4,.8,1.2,False),
      ('Prunella vulgaris',1.44,2.1,3.56,False),
      ('Ranunculus repens',4.,8.89,23.58,False)
    ],columns=['name','A','G','O','known_apomixis'])
    tab['acc']=v67.norm(tab.name).map(mapping)
    assert tab.O.gt(0).all() and tab.A.ge(0).all() and tab.G.ge(0).all()
    tab['ratio']=tab.A/tab.O
    valid=tab[tab.acc.notna()&~tab.known_apomixis].copy()
    assert not valid.acc.duplicated().any()
    meadow=valid.set_index('acc').ratio
    # No fruit in the spontaneous exclusion treatment and positive output
    # after manual crossing: ratio exactly zero for both total seeds/flower and FS.
    # Abdusalam et al 2021 DOI 10.1016/j.pld.2021.04.001, section 3.5 Fig 7.
    ger=mapping.get('geranium pratense')
    zero=pd.Series({ger:0.},dtype=float) if ger else pd.Series(dtype=float)
    new=meadow.combine_first(zero)
    strict=values.get('af_sfl',pd.Series(dtype=float))
    fs=values.get('af_fs',pd.Series(dtype=float))
    # Preserve legacy same endpoint, fill gaps only. Alternate source-priority
    # for species shared by the older compilation and the new targeted study.
    values['new_measured_sfl']=new
    values['af_sfl_v88']=strict.combine_first(new)
    values['af_sfl_new_priority']=new.combine_first(strict)
    values['af_fs_v88']=fs.combine_first(zero)
    values['af_sfl_v88_apo']=values['af_sfl_v88'].combine_first(tab[tab.acc.notna()&tab.known_apomixis].set_index('acc').ratio)
    # Strict seed/flower + independent open supplemental seed/flower only.
    # A protocol indicator distinguishes B/S from A/O, not pooled endpoints.
    openf=values['extra_flower']
    values['af_seed_v88_sensitivity']=values['af_sfl_v88'].combine_first(openf)
    values['koch_only_v88']=pd.Series(values['af_seed_v88_sensitivity'].index.isin(openf.index.difference(values['af_sfl_v88'].index)).astype(float),index=values['af_seed_v88_sensitivity'].index)
    audit['bartos_2020']={'doi':'10.1111/plb.13049','locator':'Table 2 p125, Methods p121-122','records':tab.astype(object).where(tab.notna(),None).to_dict('records'),'admitted_species':len(meadow),'known_apomixis_excluded':['Ranunculus acris'],'caveat':'apomixis not experimentally excluded; all ratios of rounded published treatment means; >1 retained; not realized selfing rate'}
    audit['abdusalam_2021']={'doi':'10.1016/j.pld.2021.04.001','locator':'Results 3.5, Figure 7','species':'Geranium pratense','ratio':0.,'reason':'zero fruit in automatic self treatment; positive outcross fruit and seeds; no denominator imputed'}
    audit['v88_strict_seed']={'n':len(values['af_sfl_v88']),'new_to_strict':len(new.index.difference(strict.index)),'overlap':len(new.index.intersection(strict.index))}
    return values,audit


def v89_source_traits(a,mapping):
    values,audit=v88_source_traits(a,mapping)
    empty=pd.Series(dtype=float)
    # Treatment-level provenance: do not convert seed/ovule or seed/head
    # into seeds/flower. Only direct paired values enter exploratory panels.
    rows=[
      ('Medicago sativa','10.1002/ece3.4256','natural population',4.1,56.2,'seedset_cross','wind/contamination not ruled out; emasculated netted controls nonzero'),
      ('Medicago sativa','10.1002/ece3.4256','managed population',4.9,67.1,'seedset_cross','wind/contamination not ruled out; not an independent species'),
      ('Knautia arvensis','10.1016/S0006-3207(02)00090-3','abstract: unmanipulated cage vs hand outcross',2.8,53.,'seedset_cross','cross denominator approximately 53%; head treatment, seed-set percentage'),
      ('Centaurium erythraea','10.1093/aob/mcr032','reported autofertility relative to hand self',.55,1.,'relative_hand_self','ratio reported directly; different reference; emasculation controls zero'),
      ('Campanula persicifolia','Samnegard et al 2011 Gardens benefit bees and enhance pollination in intensively managed farmland','11 bagged capsules with zero seeds; open seed mass positive',0.,None,'open_zero_capsule','no paired seed-count denominator; audit only'),
      ('Centaurea jacea','10.1371/journal.pone.0006751','bagged heads vs open source population',.31,35.7,'head_cross_context','different contexts; audit only'),
      ('Echium vulgare','10.1046/j.1365-2435.1999.00384.x','greenhouse exclusion',0.,None,'unpaired_zero','no paired denominator; audit only'),
      ('Scabiosa ochroleuca','10.1038/s41467-026-81198-w','65 recovered bagged heads, no viable seeds',0.,None,'unpaired_zero','head units; no paired treatment mean transcribed; audit only')
    ]
    tab=pd.DataFrame(rows,columns=['name','source','locator','excluded','reference','assay','caveat'])
    tab['acc']=v67.norm(tab.name).map(mapping)
    tab['ratio']=tab.excluded/tab.reference
    crop=a.raz.parent/'pollimcrop.csv'
    cropaudit={'status':'unavailable'}
    cropfs=empty
    if crop.exists():
        cc=pd.read_csv(crop,low_memory=False)
        assert len(cc) in [1168,1169]
        cc['acc']=v67.norm(cc.species).map(mapping)
        # Crop sensitivity only. Bagged hand supplementation (BH/BEH),
        # flower units, positive reference. Keep other units in audit.
        cc['bag']=pd.to_numeric(cc.fs_bag_m.astype(str).str.replace(',','.',regex=False),errors='coerce')
        cc['sup']=pd.to_numeric(cc.fs_sup_m.astype(str).str.replace(',','.',regex=False),errors='coerce')
        q=cc[cc.scale.astype(str).str.strip().str.lower().eq('flower')&cc.supplement_type.astype(str).str.strip().str.upper().isin(['BH','BEH'])&cc.acc.notna()&cc.bag.ge(0)&cc.sup.gt(0)].copy()
        q['ratio']=q.bag/q.sup
        q=q[np.isfinite(q.ratio)]
        cropfs=q.groupby(['acc','article_code']).ratio.median().groupby('acc').median()
        cropaudit={'status':'recovered','n_rows':len(cc),'n_eligible_rows':len(q),'n_eligible_species':len(cropfs),'sha256':hashlib.sha256(crop.read_bytes()).hexdigest(),'assay':'crop fruit-set bagged/hand supplemented; not evidence for wild populations'}
    seedset=tab[tab.assay.eq('seedset_cross')&tab.acc.notna()].groupby('acc').ratio.median()
    selfrel=tab[tab.assay.eq('relative_hand_self')&tab.acc.notna()].groupby('acc').ratio.median()
    # R. acris documented apomixis, R. canina uncertain sexual attribution:
    # drop both from mixed reproductive-assurance panels.
    exclude={mapping.get('ranunculus acris'),mapping.get('rosa canina')}
    strict=values['af_sfl_v88'];fs=values['af_fs_v88']
    base=[('sfl_cross',strict),('fs_cross',fs)]
    extended=base+[('sfl_open_supp',values['extra_flower']),('pc_open_mixed',1-values.get('pc',empty))]
    def panel(key,sources):
        parts=[];used=set()
        for assay,s in sources:
            s=s[np.isfinite(s)&s.ge(0)]
            s=s[~s.index.isin(used|exclude)]
            used.update(s.index)
            parts.append(pd.DataFrame({'ratio':s,'assay':assay}))
        z=pd.concat(parts)
        assert not z.index.duplicated().any()
        values[key]=z.ratio
        values[key+'_assay']=z.assay
        return {'n_species':len(z),'assays':{str(k):int(v) for k,v in z.assay.value_counts().items()}}
    panels={}
    for key,src in [
      ('v89_cross_core',base),
      ('v89_cross_seedset',base+[('seedset_cross',seedset)]),
      ('v89_open_core',extended),
      ('v89_open_new',extended+[('seedset_cross',seedset),('relative_hand_self',selfrel)]),
      ('v89_crop_sensitivity',extended+[('seedset_cross',seedset),('crop_fs_supp',cropfs)])
    ]:panels[key]=panel(key,src)
    # Source rows are auditable; never use unpaired zeros as a quantitative ratio.
    audit['v89']={'direct_records':tab.astype(object).where(tab.notna(),None).to_dict('records'),'crop':cropaudit,'panels':panels,'excluded_apomixis_or_uncertain':['Ranunculus acris','Rosa canina'],'interpretation':'mixed-assay exploratory only; ratios of exclusion to reference reproductive output, not realized sexual selfing'}
    return values,audit


def source_traits(a,mapping):
    v,audit=v89_source_traits(a,mapping)
    empty=pd.Series(dtype=float)
    # Tur et al 2013 Table 1: IPD (%) = loss of seed production when insects
    # excluded vs open. Mesh allows wind. These are reproductive assurance,
    # not necessarily autonomous sexual selfing. Keep as a separate B/open assay.
    rows=[
      ('Allium roseum',79.72),('Asphodelus fistulosus',0),('Bellardia trixago',0),
      ('Blackstonia perfoliata',0),('Centaurea aspera',46.42),('Centaurium erythraea',42.64),
      ('Cistus salviifolius',100),('Convolvulus althaeoides',87.50),('Convolvulus arvensis',87.03),
      ('Crepis vesicaria',97.74),('Daucus carota',82.82),('Echium sabulicola',41.70),
      ('Foeniculum vulgare',61.31),('Helichrysum stoechas',61.64),('Hypochoeris achyrophorus',96.43),
      ('Hypericum perforatum',19.74),('Lotus corniculatus',100),('Lotus cytisoides',100),
      ('Medicago litoralis',0),('Melilotus indica',0),('Melilotus segetalis',0),
      ('Parentucellia viscosa',52.54),('Potentilla reptans',98.96),('Scabiosa maritima',78.45),
      ('Silene vulgaris',96.77),('Teucrium dunense',63.84),('Verbascum sinuatum',85.02),
      ('Arenaria grandiflora',77.02),('Bellium bellidioides',75.81),('Carlina corymbosa',96.72),
      ('Crepis triasii',94.68),('Galium balearicum',76.36),('Galium cinereum',25.61),
      ('Helianthemum apenninum',93.11),('Rosmarinus officinalis',42.40),('Santolina chamaecyparissus',42.78),
      ('Sedum dasyphyllum',89.90),('Teucrium asiaticum',65.25)]
    tab=pd.DataFrame(rows,columns=['name','IPD_percent'])
    tab['site']=['SB']*27+['PM']*11
    tab['acc']=v67.norm(tab.name).map(mapping)
    tab['ratio']=1-tab.IPD_percent/100
    tur=tab[tab.acc.notna()].groupby('acc').ratio.median()
    # Independent crop B/open experiment: Ryan et al 2023, all years/cultivars
    # fruit set dependence 0.16, NOT marketable fruit dependence 0.68.
    # Negri 1984 abstract: seed/ovule 0.8/37.9 for Lotus (forage crop).
    # Onobrychis units ambiguous in abstract, not admitted.
    direct=pd.DataFrame([
      ('Rubus idaeus',.84,'crop_fs_open','10.5285/de5b4f33-f679-4798-8daf-51a314e78204','PMC10164645, results, D=0.16'),
      ('Lotus corniculatus',.8/37.9,'crop_ss_open','Negri 1984 Sementi Elette 30(3):3,13-17','abstract, ovules setting seed')
    ],columns=['name','ratio','assay','source','locator'])
    direct['acc']=v67.norm(direct.name).map(mapping)
    crop=a.raz.parent/'pollimcrop.csv'
    cps={}; ca={'status':'not_recovered'}
    if crop.exists():
        cc=pd.read_csv(crop,low_memory=False)
        assert len(cc) in [1168,1169] and {'species','scale','supplement_type','article_code'}<=set(cc.columns)
        cc['acc']=v67.norm(cc.species).map(mapping)
        ca={'status':'recovered','rows':len(cc),'source_sha256':hashlib.sha256(crop.read_bytes()).hexdigest(),'assays':{}}
        scale=cc.scale.astype(str).str.strip().str.lower()
        def num(col):
            if col not in cc:return pd.Series(np.nan,index=cc.index)
            return pd.to_numeric(cc[col].astype(str).str.strip().str.replace(',','.',regex=False),errors='coerce')
        for endpoint in ['fs','ss']:
            for ref in ['sup','open']:
                key='crop_'+endpoint+'_'+ref
                col=endpoint+'_'+('sup' if ref=='sup' else 'obs')+'_m'
                if ref=='open' and col not in cc:col=endpoint+'_nat_m'
                bag=num(endpoint+'_bag_m');den=num(col)
                eligible=cc.acc.notna()&cc.article_code.notna()&bag.ge(0)&den.gt(0)&np.isfinite(bag)&np.isfinite(den)
                if ref=='sup':eligible &= cc.supplement_type.astype(str).str.strip().str.upper().isin(['BH','BEH'])
                for unit in ['flower','all_scales']:
                    ok=eligible&(scale.eq('flower') if unit=='flower' else scale.isin(['flower','branch','inflor.','plant']))
                    d=cc.loc[ok,['acc','article_code','scale']].copy()
                    d['ratio']=bag[ok]/den[ok]
                    d=d[np.isfinite(d.ratio)]
                    # Same endpoint/reference; equal weight per study, never weight
                    # by number of crop accessions or sites.
                    s=d.groupby(['acc','article_code']).ratio.median().groupby('acc').median()
                    cps[key+'_'+unit]=s
                    ca['assays'][key+'_'+unit]={'rows':len(d),'species':len(s),'scales':{str(k):int(x) for k,x in d.scale.value_counts().items()}}
    # Remove taxa with documented or uncertain apomixis from all v90 panels.
    # H. perforatum: Matzk et al 2001 DOI 10.1046/j.1365-313x.2001.01026.x.
    exclude={mapping.get(k) for k in ('ranunculus acris','rosa canina','hypericum perforatum')}
    def prev(key):
        ar=v[key+'_assay'];return [(str(label),v[key][ar.eq(label)]) for label in ar.unique()]
    base=prev('v89_cross_seedset')
    # One wild-source priority rule, with the Tur study used only to fill
    # missing species in PC (avoids counting a study twice if in Rodger).
    pc=(1-v.get('pc',empty)).combine_first(tur)
    wild=base+[('sfl_open_supp',v['extra_flower']),('pc_open_mixed',pc)]
    cflower=[(key,cps.get(key+'_flower',empty)) for key in ['crop_fs_sup','crop_ss_sup','crop_fs_open','crop_ss_open']]
    call=[(key,cps.get(key+'_all_scales',empty).combine_first(direct[direct.assay.eq(key)&direct.acc.notna()].set_index('acc').ratio)) for key in ['crop_fs_sup','crop_ss_sup','crop_fs_open','crop_ss_open']]
    # New direct exclusion experiment: forest-gap potted Campanula, six species.
    # DOI 10.1002/ece3.7965, Methods 2.5 and Results Pollination success:
    # excluded flowers yielded no seeds; open-pollinated capsules produced seeds
    # in each species. One excluded flower per species; low replication.
    # Zero numerator / known positive denominator gives exactly zero B/open;
    # no invented open means. Separate assay, not strict population-level AF.
    camp=pd.DataFrame({'name':['Campanula glomerata','Campanula patula','Campanula persicifolia',
                       'Campanula rapunculoides','Campanula rotundifolia','Campanula trachelium'],
                       'ratio':0.,'source':'10.1002/ece3.7965','locator':'Methods 2.5; Results Pollination success; Table 5',
                       'unit':'capsule','context':'potted field experiment; one excluded flower per species; open positive'})
    camp['acc']=v67.norm(camp.name).map(mapping)
    c=camp[camp.acc.notna()].set_index('acc').ratio
    assert not c.index.duplicated().any()
    whole=[('sfl_plant_open_supp',v['extra_plant'])]
    conditional=[('seed_head_open_supp',v['extra_head']),('seed_capsule_open_supp',v['extra_capsule']),('seed_fruit_open_supp',v['extra_fruit'])]
    wild_new=wild+[('campanula_capsule_open_potted',c)]
    # No preference for cultivated measurements over directly measured wild.
    panels={}
    for key,src in [
      ('v90_cross',base),('v90_wild',wild),
      ('v90_crop_flower',wild+cflower),
      ('v90_crop_all',wild+call),
      ('v90_crop_open',wild+[p for p in call if p[0].endswith('_open')]),
      ('v91_crop_priority',call+wild),
      ('v92_wild_new',wild_new),
      ('v92_wild_total',wild_new+whole),
      ('v92_wild_conditional',wild_new+whole+conditional),
      ('v92_crop_extended',wild_new+whole+conditional+call)
    ]:
        parts=[];used=set()
        for label,s in src:
            s=s[np.isfinite(s)&s.ge(0)&~s.index.isin(exclude|used)]
            used.update(s.index)
            parts.append(pd.DataFrame({'ratio':s,'assay':label}))
        z=pd.concat(parts)
        assert not z.index.duplicated().any()
        v[key]=z.ratio;v[key+'_assay']=z.assay
        panels[key]={'species':len(z),'assays':{str(k):int(x) for k,x in z.assay.value_counts().items()}}
    # Same-species cross-source contrast (descriptive, no assumed equivalence).
    pairs=[]
    for label,s in call:
        pair=pd.concat([v['v90_wild'].rename('wild'),s.rename('crop')],axis=1).dropna()
        pairs.append({'assay':label,'n':len(pair),'median_crop_minus_wild':float((pair.crop-pair.wild).median()) if len(pair) else None,'species':pair.index.tolist()})
    audit['v90']={'paired_crop_wild':pairs,'Tur_2013':{'doi':'10.1371/journal.pone.0078294','records':tab.astype(object).where(tab.notna(),None).to_dict('records'),'mapped':len(tur),'not_in_Rodger':int(len(tur.index.difference(v.get('pc',empty).index))),'note':'B/open, wind possible, reported IPD bounded; not sexual-selfing estimates'},
        'crop_direct':direct.astype(object).where(direct.notna(),None).to_dict('records'),'crop':ca,
        'panels':panels,'excluded':['Ranunculus acris','Rosa canina','Hypericum perforatum']}
    audit['v92']={'campanula_records':camp.astype(object).where(camp.notna(),None).to_dict('records'),
        'new_mapped':int(len(c.index.difference(v['v90_wild'].index))),
        'note':'Wild baseline takes priority; potted zero result, whole-plant and conditional endpoints added only as separate-assay sensitivity; not identical measures of autonomous selfing.'}
    return v,audit

def main():
    p=argparse.ArgumentParser()
    for key in ['native','geography','islands','dispersal','selfing','tree','wcvp','fd','output','raz','floraveg','baseline','pc']:p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    w=pyreadr.read_r(str(a.wcvp/'wcvp_names.rda'));mapping=v67.registry(w[next(iter(w))]);del w
    j,ja=v67.reconcile(pd.read_csv(a.dispersal,low_memory=False),'Accepted_Name','Seed_Dispersal_Category',mapping,{'Hydrochory','Zoochory','Autochory','Anemochory'})
    traits,extra_audit=source_traits(a,mapping)
    audit={'dispersal':ja,**extra_audit}
    if a.selfing.exists():
        ledger=pd.read_csv(a.selfing,dtype=str)
        # This is the source-derived direct ledger; never infer from genus.
        required={'accepted_species','trait_name','normalized_value','resolution_status','selected_quality'}
        assert required<=set(ledger),list(ledger.columns)
        l=ledger[ledger.resolution_status.eq('resolved')&ledger.selected_quality.str.lower().isin(['high','medium'])].copy()
        audit['selfing_ledger']={'rows':len(ledger),'resolved_high_medium':len(l),'schema':'resolved direct cells, single-state only'}
        print('SELFING_LEDGER',audit['selfing_ledger'],flush=True)
        for key,axis,states in [('auto','autonomous_selfing_capacity',{'autonomous':1.,'delayed':1.,'absent':0.}),('sc','self_incompatibility',{'SC':1.,'SI':0.}),('mating','mating_system',{'predominantly_selfing':1.,'obligate_selfing':1.,'predominantly_outcrossing':0.})]:
            q=l[l.trait_name.eq(axis)].copy();q['v']=q.normalized_value.map(states)
            z,log=v67.reconcile(q,'accepted_species','v',mapping,{0.,1.})
            traits[key]=z.set_index('accepted_species').v;audit[key]=log
    fd=pd.read_csv(a.fd/'FD_SPECIES.csv');nn=pd.read_csv(a.fd/'FD_NULL.csv')
    fd['acc']=v67.norm(fd.plant).map(mapping);nn['acc']=v67.norm(nn.plant).map(mapping)
    # Drop conflicting/collapsed source names rather than average taxonomic ambiguities.
    fd=fd[fd.acc.notna()];dup=fd[fd['mode'].eq('all')].acc.value_counts();fd=fd[fd.acc.isin(dup[dup==1].index)]
    nn=nn[nn.acc.isin(fd.acc)]
    prim=fd[fd['mode'].eq('all')].set_index('acc')
    base=pd.read_csv(a.baseline/'FD_SPECIES.csv');base['acc']=v67.norm(base.plant).map(mapping)
    base=base[base['mode'].eq('all')&base.acc.notna()];base=base[~base.acc.duplicated(keep=False)]
    fixed=set(base.loc[base.webs.ge(3)&base.sources.ge(2),'acc'])
    admitted=prim[prim.webs.ge(3)&prim.sources.ge(2)&prim.index.isin(fixed)]
    alln=pd.read_pickle(a.native);alln=alln[alln.origin_status.eq('native')].dropna(subset=['acc','wfam'])
    alln=alln.drop_duplicates(['island_id','acc'])
    N=alln.groupby('island_id').acc.nunique()
    geo=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2','island_latitude','island_longitude']).drop_duplicates('island_id').set_index('island_id')
    geo=geo.join(pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km']+v65.PCS).drop_duplicates('island_id').set_index('island_id'),how='inner').dropna().join(N.rename('N'))
    geo=geo[geo.analysis_regime.eq('northern_midlatitude')&geo.N.ge(50)&geo.area_km2.gt(0)&geo.distance_to_continent_km.ge(0)].copy()
    geo=geo.join(alln[['island_id','l3']].drop_duplicates().set_index('island_id'),how='inner')
    geo['li']=np.log10(1+geo.distance_to_continent_km);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N)
    C0=pd.read_csv(a.tree,index_col=0)
    assert list(C0.index)==list(C0.columns)
    tx=pd.DataFrame({'raw':C0.index});tx['acc']=v67.norm(tx.raw).map(mapping)
    tx=tx[tx.acc.notna()&~tx.acc.duplicated(keep=False)].set_index('acc')
    C0=C0.loc[tx.raw,tx.raw].copy();C0.index=tx.index;C0.columns=tx.index
    # Same FD name and exact source tree tip, then WCVP accepted-name normalization.
    matches=set(C0.index);fmap=v67.unique_map(alln,'acc','wfam')
    out={'source_audit':audit,'fd_species':len(prim),'fd_admitted':len(admitted),'panels':{}}
    for panel in ['europe','north_midlatitude']:
        h=geo.copy()
        if panel=='europe':h=h[h.island_latitude.between(35,60)&h.island_longitude.between(-30,45)].copy()
        reg=h.groupby('l3').li.agg(['size','nunique']);h=h[h.l3.isin(reg[(reg['size']>=5)&(reg['nunique']>=2)].index)].copy()
        if len(h):h['li']=(h.li-h.li.mean())/h.li.std(ddof=0)
        o=alln[alln.island_id.isin(h.index)]
        co=o.groupby('acc').island_id.nunique()
        overlap=prim.index.intersection(co.index);ad=admitted.index.intersection(co.index)
        data=[];pools={}
        for p in ad:
            q=o[o.acc.eq(p)];hh=h[h.l3.isin(q.l3.unique())];yy=hh.index.isin(q.island_id)
            slope=stage1(hh,yy)
            if not np.isfinite(slope):continue
            pools[p]=(hh,np.asarray(yy))
            data.append({'acc':p,'score':slope,'records':len(q),'genus':p.split()[0]})
        d=pd.DataFrame(data,columns=['acc','score','records','genus']).set_index('acc')
        d['family']=d.index.map(fmap);d['symmetry']=d.index.map(prim.symmetry)
        d['disp']=d.index.map(j.set_index('Accepted_Name').Seed_Dispersal_Category)
        for k,v in traits.items():d[k]=d.index.map(v)
        for k in ['v92_wild_new','v92_wild_total','v92_wild_conditional','v92_crop_extended','v91_crop_priority','v90_cross','v90_wild','v90_crop_flower','v90_crop_all','v90_crop_open','v89_cross_core','v89_cross_seedset','v89_open_core','v89_open_new','v89_crop_sensitivity','new_measured_sfl','af_sfl_v88','af_sfl_new_priority','af_fs_v88','af_sfl_v88_apo','af_seed_v88_sensitivity','koch_only_v88','auto','sc','mating','af_fs','af_sfl','distance','pc','koch_seed','af_seed_extended','koch_only','extra_flower','extra_plant','extra_fruit','extra_capsule','extra_head','open_supp_total','plant_unit']:
            if k not in d:d[k]=np.nan
        d['tree']=d.index.isin(matches)
        gap=d[d.tree][['v92_wild_new','v92_wild_total','v92_wild_conditional','v92_crop_extended','v91_crop_priority','v90_cross','v90_wild','v90_crop_flower','v90_crop_all','v90_crop_open','v89_cross_core','v89_cross_seedset','v89_open_core','v89_open_new','v89_crop_sensitivity','new_measured_sfl','af_sfl_v88','af_sfl_new_priority','af_fs_v88','af_sfl_v88_apo','af_seed_v88_sensitivity','koch_only_v88','disp','auto','sc','mating','distance','af_fs','af_sfl','pc','extra_flower','extra_plant','extra_fruit','extra_capsule','extra_head','open_supp_total','af_seed_extended']].notna()
        # Only published FD plant names and coverage flags, never island occurrence data or trait values.
        gap.to_csv(a.output/('FD_COVERAGE_'+panel+'.csv'))
        pp=dict(islands=len(h),blocks=h.spatial_block.nunique(),regions=h.l3.nunique(),recorded_native_species=o.acc.nunique(),exact_fd_overlap=len(overlap),admitted_overlap=len(ad),eligible_scores=len(d),tree=int(d.tree.sum()),tree_dispersal=int((d.tree&d.disp.notna()).sum()),tree_auto=int((d.tree&d.auto.notna()).sum()),tree_dispersal_auto=int((d.tree&d.disp.notna()&d.auto.notna()).sum()),tree_dispersal_sc=int((d.tree&d.disp.notna()&d.sc.notna()).sum()),tree_dispersal_mating=int((d.tree&d.disp.notna()&d.mating.notna()).sum()),tree_distance=int((d.tree&d.distance.notna()).sum()),tree_af_fs=int((d.tree&d.af_fs.notna()).sum()),tree_distance_af_fs=int((d.tree&d.distance.notna()&d.af_fs.notna()).sum()),tree_distance_auto=int((d.tree&d.distance.notna()&d.auto.notna()).sum()),tree_distance_af_sfl=int((d.tree&d.distance.notna()&d.af_sfl.notna()).sum()),tree_pc=int((d.tree&d.pc.notna()).sum()),tree_distance_pc=int((d.tree&d.distance.notna()&d.pc.notna()).sum()),tree_families=int(d.loc[d.tree,'family'].nunique()),models={})
        for k in ['v92_wild_new','v92_wild_total','v92_wild_conditional','v92_crop_extended','v91_crop_priority','v90_cross','v90_wild','v90_crop_flower','v90_crop_all','v90_crop_open','v89_cross_core','v89_cross_seedset','v89_open_core','v89_open_new','v89_crop_sensitivity','new_measured_sfl','af_sfl_v88','af_sfl_new_priority','af_fs_v88','af_sfl_v88_apo','af_seed_v88_sensitivity','koch_only_v88','koch_seed','af_seed_extended','extra_flower','extra_plant','extra_fruit','extra_capsule','extra_head','open_supp_total']:
            pp['tree_'+k]=int((d.tree&d[k].notna()).sum());pp['tree_distance_'+k]=int((d.tree&d.distance.notna()&d[k].notna()).sum())
        pp['tree_distance_supplemented_only']=int((d.tree&d.distance.notna()&d.koch_only.eq(1)).sum())
        # Public FD taxon-level support exported only as counts; no island occurrence or selfing rows.
        block_cache={}
        for mode in ['all','noBombus','no4']:
            tab=fd[fd['mode'].eq(mode)].set_index('acc')
            nd=nn[nn['mode'].eq(mode)].set_index('acc')
            q=d[d.tree].join(tab[['red','red5','anyred','extra_uncovered','large_exposure','nbee']]).sort_index()
            for label,ctrl,axis in [
                ('v90_legacy_strict',['rich','dist','af','moderation'],'af_sfl_v88'),
                ('v90_legacy_mode',['rich','dist','disp','af','moderation'],'af_sfl_v88'),
                ('v90_cross_buffer',['rich','dist','assay','af','moderation'],'v90_cross'),
                ('v90_cross_mode_buffer',['rich','dist','disp','assay','af','moderation'],'v90_cross'),
                ('v90_wild_buffer',['rich','dist','assay','af','moderation'],'v90_wild'),
                ('v90_wild_mode_buffer',['rich','dist','disp','assay','af','moderation'],'v90_wild'),
                ('v90_crop_flower_buffer',['rich','dist','assay','af','moderation'],'v90_crop_flower'),
                ('v90_crop_flower_mode_buffer',['rich','dist','disp','assay','af','moderation'],'v90_crop_flower'),
                ('v90_crop_all_buffer',['rich','dist','assay','af','moderation'],'v90_crop_all'),
                ('v90_crop_all_mode_buffer',['rich','dist','disp','assay','af','moderation'],'v90_crop_all'),
                ('v90_crop_open_buffer',['rich','dist','assay','af','moderation'],'v90_crop_open'),
                ('v90_crop_open_mode_buffer',['rich','dist','disp','assay','af','moderation'],'v90_crop_open'),
                ('v90_wild_vector_dispersal',['rich','dist','disp','coarse_disp','assay','af','moderation'],'v90_wild'),
                ('v90_crop_vector_dispersal',['rich','dist','disp','coarse_disp','assay','af','moderation'],'v90_crop_all'),
                ('v91_crop_priority_buffer',['rich','dist','assay','af','moderation'],'v91_crop_priority'),
                ('v91_crop_priority_exposure',['rich','dist','assay','af','exposure','moderation'],'v91_crop_priority'),
                ('v91_wild_exposure_distance',['rich','dist','assay','af','exposure','moderation'],'v90_wild'),
                ('v91_crop_exposure_distance',['rich','dist','assay','af','exposure','moderation'],'v90_crop_all'),
                ('v91_wild_no_fabaceae',['rich','dist','assay','af','moderation'],'v90_wild'),
                ('v91_crop_no_fabaceae',['rich','dist','assay','af','moderation'],'v90_crop_all'),
                ('v92_wild_new_buffer',['rich', 'dist', 'assay', 'af', 'moderation'],'v92_wild_new'),
                ('v92_wild_new_exposure',['rich', 'dist', 'assay', 'af', 'exposure', 'moderation'],'v92_wild_new'),
                ('v92_wild_new_joint_mod',['rich', 'dist', 'assay', 'af', 'exposure', 'exposure_moderation', 'moderation'],'v92_wild_new'),
                ('v92_wild_new_exposure_no_fabaceae',['rich', 'dist', 'assay', 'af', 'exposure', 'moderation'],'v92_wild_new'),
                ('v92_wild_new_joint_mod_no_fabaceae',['rich', 'dist', 'assay', 'af', 'exposure', 'exposure_moderation', 'moderation'],'v92_wild_new'),
                ('v92_wild_new_buffer_no_fabaceae',['rich', 'dist', 'assay', 'af', 'moderation'],'v92_wild_new'),
                ('v92_wild_total_buffer',['rich', 'dist', 'assay', 'af', 'moderation'],'v92_wild_total'),
                ('v92_wild_total_exposure',['rich', 'dist', 'assay', 'af', 'exposure', 'moderation'],'v92_wild_total'),
                ('v92_wild_total_joint_mod',['rich', 'dist', 'assay', 'af', 'exposure', 'exposure_moderation', 'moderation'],'v92_wild_total'),
                ('v92_wild_total_exposure_no_fabaceae',['rich', 'dist', 'assay', 'af', 'exposure', 'moderation'],'v92_wild_total'),
                ('v92_wild_total_joint_mod_no_fabaceae',['rich', 'dist', 'assay', 'af', 'exposure', 'exposure_moderation', 'moderation'],'v92_wild_total'),
                ('v92_wild_total_buffer_no_fabaceae',['rich', 'dist', 'assay', 'af', 'moderation'],'v92_wild_total'),
                ('v92_wild_conditional_buffer',['rich', 'dist', 'assay', 'af', 'moderation'],'v92_wild_conditional'),
                ('v92_wild_conditional_exposure',['rich', 'dist', 'assay', 'af', 'exposure', 'moderation'],'v92_wild_conditional'),
                ('v92_wild_conditional_joint_mod',['rich', 'dist', 'assay', 'af', 'exposure', 'exposure_moderation', 'moderation'],'v92_wild_conditional'),
                ('v92_wild_conditional_exposure_no_fabaceae',['rich', 'dist', 'assay', 'af', 'exposure', 'moderation'],'v92_wild_conditional'),
                ('v92_wild_conditional_joint_mod_no_fabaceae',['rich', 'dist', 'assay', 'af', 'exposure', 'exposure_moderation', 'moderation'],'v92_wild_conditional'),
                ('v92_wild_conditional_buffer_no_fabaceae',['rich', 'dist', 'assay', 'af', 'moderation'],'v92_wild_conditional'),
                ('v92_crop_extended_buffer',['rich', 'dist', 'assay', 'af', 'moderation'],'v92_crop_extended'),
                ('v92_crop_extended_exposure',['rich', 'dist', 'assay', 'af', 'exposure', 'moderation'],'v92_crop_extended'),
                ('v92_crop_extended_joint_mod',['rich', 'dist', 'assay', 'af', 'exposure', 'exposure_moderation', 'moderation'],'v92_crop_extended'),
                ('v92_crop_extended_exposure_no_fabaceae',['rich', 'dist', 'assay', 'af', 'exposure', 'moderation'],'v92_crop_extended'),
                ('v92_crop_extended_joint_mod_no_fabaceae',['rich', 'dist', 'assay', 'af', 'exposure', 'exposure_moderation', 'moderation'],'v92_crop_extended'),
                ('v92_crop_extended_buffer_no_fabaceae',['rich', 'dist', 'assay', 'af', 'moderation'],'v92_crop_extended'),
                ('v92_v90_wild_joint_mod',['rich','dist','assay','af','exposure','exposure_moderation','moderation'],'v90_wild'),
                ('v92_v90_wild_joint_mod_no_fabaceae',['rich','dist','assay','af','exposure','exposure_moderation','moderation'],'v90_wild'),
                ('v92_v90_wild_exposure_no_fabaceae',['rich','dist','assay','af','exposure','moderation'],'v90_wild'),
                ('v92_v90_crop_all_joint_mod',['rich','dist','assay','af','exposure','exposure_moderation','moderation'],'v90_crop_all'),
                ('v92_v90_crop_all_joint_mod_no_fabaceae',['rich','dist','assay','af','exposure','exposure_moderation','moderation'],'v90_crop_all'),
                ('v92_v90_crop_all_exposure_no_fabaceae',['rich','dist','assay','af','exposure','moderation'],'v90_crop_all'),
                ('v90_wild_exposure',['rich','dist','disp','assay','af','exposure','moderation'],'v90_wild'),
                ('v90_crop_exposure',['rich','dist','disp','assay','af','exposure','moderation'],'v90_crop_all')]:
                x=q.copy();x['self_value']=x[axis] if axis else 0.
                if 'coarse_disp' in ctrl:x['disp']=x.disp.map({'Autochory':'autochory','Zoochory':'external_vector','Hydrochory':'external_vector','Anemochory':'external_vector'})
                if 'assay' in ctrl:x['assay_type']=x[axis+'_assay']
                if axis=='af_seed_v88_sensitivity':x['koch_only']=x.koch_only_v88
                need=['red','score']+(['nbee'] if ctrl else [])+(['disp'] if 'disp' in ctrl else [])+(['distance'] if 'dist' in ctrl else [])+(['self_value'] if axis else [])
                if 'assay' in ctrl:need+=['assay_type']
                if 'exposure' in ctrl:need+=['large_exposure']
                x=x.dropna(subset=need)
                if label.endswith('_no_fabaceae'):x=x[x.family.notna()&~x.family.astype(str).str.casefold().isin(['fabaceae','leguminosae'])]
                if label=='distance_family':
                    x=x[x.family.notna()];x=x[x.family.isin(x.family.value_counts()[lambda v:v>=3].index)]
                if label=='distance_bilateral':x=x[x.symmetry.eq(1)]
                if label=='distance_nonbilateral':x=x[x.symmetry.eq(0)]
                C=C0.loc[x.index,x.index].to_numpy(float) if len(x) else np.zeros((0,0))
                for metric in ['red']:
                    y=x.score.to_numpy();null=nd.loc[x.index].filter(regex='^n[0-9]+$').to_numpy(float) if len(x) else None
                    r=fit(x,C,metric,ctrl,y,null)
                    if r['status']=='fit' and ('af' in ctrl or label=='distance') and metric=='red':
                        # Delete each spatial block from stage one, holding all stage-two taxa fixed.
                        b=sorted(set().union(*(set(pools[p][0].spatial_block) for p in x.index)))
                        X=design(x,metric,ctrl);z=[]
                        for block in b:
                            slopes=[]
                            for p in x.index:
                                if (p,block) not in block_cache:
                                    hh,yy=pools[p];m=hh.spatial_block.ne(block).to_numpy()
                                    block_cache[p,block]=stage1(hh[m],yy[m])
                                slopes.append(block_cache[p,block])
                            if np.isfinite(slopes).all():z.append(float(v66.pgls(np.array(slopes),X,C,.5)['b'][-1 if 'moderation' in ctrl else 1]))
                        r['block_loo_n']=len(z);r['block_loo_total']=len(b)
                        r['block_loo_range']=[min(z),max(z)] if z else None
                        if len(z)==len(b) and len(b)>1:
                            zz=np.array(z);se=np.sqrt((len(b)-1)/len(b)*np.sum((zz-zz.mean())**2));center=r['models']['0.5']['red_by_af']['beta'] if 'moderation' in ctrl else r['models']['0.5']['beta']
                            r['block_moderation_jackknife_ci95' if 'moderation' in ctrl else 'block_jackknife_ci95']=[float(center-t.ppf(.975,len(b)-1)*se),float(center+t.ppf(.975,len(b)-1)*se)]
                    pp['models'][mode+'/'+label+'/'+metric]=r
        out['panels'][panel]=pp
        print('PANEL',panel,json.dumps({k:v for k,v in pp.items() if k!='models'}),flush=True)
    (a.output/'DECISION.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print(json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()

