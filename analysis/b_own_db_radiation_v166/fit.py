"""Matched-response macro drivers and decoupling; no outcome-driven site subset."""
import argparse,pathlib,json,sys
import numpy as np,pandas as pd
from carrier import r,K,GEO,supp
from context import AUTO,PL,FD,FD_E
GROUPS={'area':['area'],'mainland_isolation':['outer_gap'],'interisland_isolation':['inner_gap','neighbor_area_250'],
        'terrain':['within_relief','within_fragment'],'environmental_heterogeneity':['within_climate'],
        'reproductive_assurance':[AUTO],'visitor_functional_diversity':[FD],'natural_pollen_adequacy':[PL],
        'compatibility_proxy':['compatibility_proxy'],'assurance_x_fragmentation':['auto_x_fragment'],'FD_x_heterogeneity':['fd_x_heterogeneity']}
BIO=[AUTO,FD,PL,'compatibility_proxy','auto_x_fragment','fd_x_heterogeneity']
def groups(x):
    return {k:[u for u in v if u in x] for k,v in GROUPS.items() if any(u in x for u in v)}
def primary_response(kind,y):
    k=y.split(' minus ')
    if len(k)==1:return True
    return k[0]==('split_density' if kind=='dated' else 'endemic_full' if kind=='count' else 'endemic')
def contrast_cv(d,ys,xs,gg,kind):
    """Five whole spatial folds; train-only scale+genus FE, equal-island weights.
    Directly score standardized paired contrast with same test species/rows."""
    if len(ys)<2:return None
    n=d.groupby('block').island_id.nunique();loads=[0]*5;assign={}
    for b in sorted(n.index,key=lambda b:(-n[b],str(b))):
        i=int(np.argmin(loads));assign[b]=i;loads[i]+=int(n[b])
    fold=d.block.map(assign);scores=[];held=0
    labels=[ys[0]+' minus '+k for k in ys[1:]]
    for i in range(5):
        tr=d[fold.ne(i)].copy();te=d[fold.eq(i)].copy()
        repeat=tr.genus.value_counts();repeat=repeat[repeat.ge(2)].index
        tr=tr[tr.genus.isin(repeat)];te=te[te.genus.isin(repeat)]
        if len(tr)<200 or tr.genus.nunique()<20 or len(te)<30 or te.island_id.nunique()<5:continue
        cols=xs+ys;w=(1/tr.groupby('island_id').island_id.transform('size')).to_numpy()
        aa=tr[cols].to_numpy(float);zz=te[cols].to_numpy(float)
        mu=np.average(aa,axis=0,weights=w);sd=np.sqrt(np.average((aa-mu)**2,axis=0,weights=w))
        if np.any(sd<=1e-10):continue
        aa=(aa-mu)/sd;zz=(zz-mu)/sd
        z=pd.DataFrame(aa*w[:,None],columns=cols,index=tr.index)
        mg=z.groupby(tr.genus).sum().div(pd.Series(w,index=tr.index).groupby(tr.genus).sum(),axis=0)
        aa=aa-mg.reindex(tr.genus).to_numpy();zz=zz-mg.reindex(te.genus).to_numpy()
        k=len(xs);X,Y=aa[:,:k]*np.sqrt(w)[:,None],aa[:,k:]*np.sqrt(w)[:,None]
        if np.linalg.matrix_rank(X)<k:continue
        def loss(cols):
            ix=[xs.index(x) for x in cols]
            beta=np.linalg.lstsq(X[:,ix],Y,rcond=None)[0]
            e=zz[:,k:]-zz[:,ix]@beta
            diff=e[:,[0]]-e[:,1:]
            return pd.DataFrame(diff**2,columns=labels,index=te.index).groupby(te.island_id).mean().mean().to_numpy()
        full=loss(xs);gain={name:loss([x for x in xs if x not in v])-full for name,v in gg.items()}
        scores.append((full,gain));held+=te.island_id.nunique()
    if not scores:return {'supported_folds':0}
    return {'supported_folds':len(scores),'held_islands_across_folds':int(held),
       'full_contrast_mse':dict(zip(labels,np.mean([a for a,b in scores],axis=0).tolist())),
       'unique_contrast_mse_gain':{key:{y:{'mean':float(v[:,i].mean()),'positive_folds':int((v[:,i]>0).sum())} for i,y in enumerate(labels)} for key in gg for v in [np.stack([b[key] for a,b in scores])]}}
def cluster_moments(q,ys,xs,targets):
    # Export only whole-panel pooled sandwich score crossproducts, not cluster
    # memberships or per-cluster scores. Actions independently recomputes SE/p.
    from robustness import prepare
    sm,z=prepare(q,ys,xs,True);assert z is not None
    X,Y,gg,bb,w,d=z;n,ng,nb=sm['n'],sm['genera'],sm['blocks'];k=len(xs)
    beta=np.linalg.lstsq(X,Y,rcond=None)[0];out={}
    for label in sorted(set(t['response'] for t in targets)):
        u=label.split(' minus ');j=ys.index(u[0])
        e=Y[:,j]-X@beta[:,j]
        if len(u)==2:
            l=ys.index(u[1]);e=e-(Y[:,l]-X@beta[:,l])
        score=X*e[:,None]
        def meat(labels):
            ix=pd.factorize(labels)[0];G=ix.max()+1;s=np.zeros((G,k));np.add.at(s,ix,score)
            return G/(G-1)*(n-1)/(n-k-ng)*(s.T@s)
        out[label]=(meat(gg)+meat(bb)-meat(gg*(nb+1)+bb)).tolist()
    return {'df':min(ng,nb)-1,'pooled_score_covariances':out}
def fit(d,ys,xs,kind,cv=False):
    # Clean once, drop constant nuisance only; never silently drop biological/geographic targets.
    q=r.v.clean(d,ys,xs)
    act=[x for x in xs if x in GEO+BIO or not len(q) or q[x].nunique()>1]
    gs=groups(act)
    p=r.model(q,ys,act,gs,cv)
    m=p['result'];p['predictors']=act;p['groups']=gs;p['constant_nuisance_dropped']=[x for x in xs if x not in act]
    if m['status']=='fit':
        m['models']=[t for t in m['models'] if primary_response(kind,t['response'])]
        mo=m['anonymous_moments'];M=np.asarray(mo['matrix']);k=len(act)
        yy=M[k:,k:];err=yy-M[k:,:k]@np.linalg.solve(M[:k,:k],M[:k,k:])
        def cor(v):
            s=np.sqrt(np.diag(v));z=v/s[:,None]/s[None,:]
            return {ys[j]:float(z[0,j]) for j in range(1,len(ys))}
        p['within_genus_correlations']=cor(yy);p['full_residual_correlations']=cor(err)
        if cv:
            p['held_contrast']=contrast_cv(q,ys,act,gs,kind)
            if kind=='dated':p['primary_cluster_moments']=cluster_moments(q,ys,act,m['models'])
    return p
def join(d,ctx,names):
    x=d.copy();extra=[]
    for n in names:
        t=ctx[n];extra+=list(t.columns.difference(K,sort=False));x=x.merge(t,on=K,validate='one_to_one')
    return x,extra
def holm(out):
    families={}
    for p in out['panels']:
        key= p['family']
        for t in p['fit']['result'].get('models',[]):
            if 'p' not in t:continue
            fam=key+'_'+t['type'];families.setdefault(fam,[]).append(t)
    for k,tt in families.items():
        h=0
        for j,t in enumerate(sorted(tt,key=lambda t:t['p'])):
            h=max(h,min(1,(len(tt)-j)*t['p']));t['p_holm_family']=h
    out['test_families']={k:len(v) for k,v in families.items()}
def main(p,output,context_dir=None):
    c=p/'v166_carrier';q=context_dir or p/'v166_context'
    rec=json.loads((c/'receipt.json').read_text());cr=json.loads((q/'receipt.json').read_text())
    context={n:pd.read_csv(q/(n+'.csv.gz'),dtype={'island_id':str}) for n in ['projected_auto','projected_PL','local_auto','local_PL','SC_proxy','projected_FD','local_FD']}
    gonly=p/'v166_globalonly'
    if (gonly/'receipt.json').exists() and q.name=='v166_context':
        context['global_source_only_FD']=pd.read_csv(gonly/'projected_FD.csv.gz',dtype={'island_id':str})
        cr['global_source_only_sensitivity']=json.loads((gonly/'receipt.json').read_text())
    hist=pd.read_csv(p/'v155_past_matched.csv',dtype={'island_id':str});assert len(hist)==4526 and hist.island_id.is_unique
    from scipy.stats import spearmanr
    def alignment(n1,k1,n2,k2):
        z=context[n1][K+[k1]].merge(context[n2][K+[k2]].rename(columns={k2:'comparison'}),on=K,validate='one_to_one')
        a=z.groupby('island_id')[[k1,'comparison']].mean()
        return {'rows':len(z),'islands':len(a),'spearman_equal_island_descriptive':float(spearmanr(a[k1],a.comparison).statistic) if len(a)>=3 and a[k1].nunique()>1 and a.comparison.nunique()>1 else None,'mean_difference':float((a[k1]-a.comparison).mean()) if len(a) else None,'not_independent_source_overlap':True}
    align={'local_vs_projected_FD':alignment('local_FD',FD,'projected_FD',FD),'local_vs_projected_auto':alignment('local_auto',AUTO,'projected_auto',AUTO),'SC_vs_projected_auto':alignment('SC_proxy','compatibility_proxy','projected_auto',AUTO)}
    out={'scope':'All owner-ledger native/endemic known species first; expanded exact-date and undated matching without old biotic gate. Equal-island WLS, genus FE, two-way genus/spatial clustered inference. Paired standardized slopes estimate differential associations, not causal decoupling or literal net speciation. Projected measurements and guild partners are NOT local realizations. BM/fixed OU10 and functional trait diffusion on identical species within each panel. Relative climate rates are opportunity-scaled, not necessarily niche width.','carrier':rec,'context':cr,'alignment':align,'panels':[]}
    def save(axis,kind,scope,family,dd,ys,xx,withcv=False):
        f=fit(dd,ys,xx,kind,withcv)
        out['panels'].append({'axis':axis,'kind':kind,'scope':scope,'family':family,'fit':f})
        print(scope,axis,f['support'],f['result']['status'],flush=True)
    for design in rec['panels']:
        axis,kind,x,y=design['axis'],design['kind'],design['x'],design['y']
        d=pd.read_csv(c/(axis+'.csv.gz'),dtype={'island_id':str})
        save(axis,kind,'geo_all_available','geo_'+kind,d,y,x,True)
        # Fit geographic/biotic comparison on exactly the same jointly measured
        # source coverage. All context variables are nonfocal.
        dd,ext=join(d,context,['projected_auto','projected_FD'])
        dd=r.v.clean(dd,y,x+ext)
        nuisance=[k for k in ext if k not in [AUTO,FD]]
        save(axis,kind,'geo_matched_joint','matched_geo_'+kind,dd,y,x+nuisance)
        save(axis,kind,'projected_joint','primary_'+kind,dd,y,x+ext,True)
        if kind=='dated':
            # Fixed no-LGM historical stratum, not geological origin.
            z=dd.merge(hist,on='island_id',validate='many_to_one')
            save(axis,kind,'projected_joint_no_LGM','historical',z[z.no_lgm_connection.eq(1)],y,x+ext)
            save(axis,kind,'projected_joint_count_conditioned','count_conditioned',dd,y,x+ext+['log_n_species'])
            # Prespecified interactions motivated by v162/v164, separate family.
            z=dd.copy()
            for tag,a0,b0 in [('auto_x_fragment',AUTO,'within_fragment'),('fd_x_heterogeneity',FD,'within_climate')]:
                w=1/z.groupby('island_id').island_id.transform('size')
                vals=[]
                for name in [a0,b0]:
                    vv=z[name].to_numpy(float);mu=np.average(vv,weights=w);sd=np.sqrt(np.average((vv-mu)**2,weights=w));vals.append((vv-mu)/sd if sd>0 else np.full(len(vv),np.nan))
                z[tag]=vals[0]*vals[1]
            save(axis,kind,'projected_moderation','moderation',z,y,x+ext+['auto_x_fragment','fd_x_heterogeneity'])
        # Supplemental independent proxy and PL protocol, without pretending they are synonymous.
        specs=[('SC_FD_sensitivity',['SC_proxy','projected_FD']),
                            ('projected_joint_plus_PL',['projected_auto','projected_FD','projected_PL']),
                            ('local_FD_only',['local_FD']),
                            ('local_FD_projected_auto',['projected_auto','local_FD']),
                            ('all_local',['local_auto','local_FD'])]
        if 'global_source_only_FD' in context:specs.append(('global_source_only_sensitivity',['projected_auto','global_source_only_FD']))
        for scope,names in specs:
            # Restrict secondary models to core count, continuous traits and coordinate/guild panels.
            if scope!='SC_FD_sensitivity' and axis not in ['full_ledger_counts','undated_climate','coordinate_only','height_max','seed_mass_mean','reported_guild']:continue
            z,ex=join(d,context,names)
            save(axis,kind,scope,scope+'_'+kind,z,y,x+ex)
        output.write_text(json.dumps(out,separators=(',',':'),allow_nan=False,default=lambda o:o.item() if isinstance(o,np.generic) else str(o)))
    holm(out)
    output.write_text(json.dumps(out,separators=(',',':'),allow_nan=False,default=lambda o:o.item() if isinstance(o,np.generic) else str(o)))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);p.add_argument('--output',required=True);p.add_argument('--context-dir');q=p.parse_args();main(pathlib.Path(q.private),pathlib.Path(q.output),pathlib.Path(q.context_dir) if q.context_dir else None)
