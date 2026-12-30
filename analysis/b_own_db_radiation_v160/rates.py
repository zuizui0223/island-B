"""Phylogenetic contrast rate profiles, on a fixed same-species island/genus carrier.
BM and stationary OU covariance of contrasts; per-group effective diffusion
and pooled alpha grid, composite likelihood since species repeat across islands.
No invented branch dates. Strict pure-birth candidate clades are a separate audit.
"""
import argparse,hashlib,json,math,pathlib,sys,collections
import numpy as np,pandas as pd
from scipy.linalg import helmert,solve_triangular
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v159'),str(ROOT/'b_own_db_radiation_v158'),str(ROOT/'b_own_db_radiation_v157')]
import gift_structural_fit as gift
import raster_availability as ra
from trait_ontology import f,j,v,KEYS,load_centroids,model
from tree_index import load,selftest as tree_test
# 0 is BM; grid OU half lives in My; fixed 10 Ma for driver comparisons.
HL=[None,1.,2.,5.,10.,20.,50.,100.,200.]
FIX=HL.index(10.)
MIN_TIP_DISTANCE=.01
RATE_SCALE=.01
def contrast_stats(D,Y):
    n=len(D);H=helmert(n,full=False);Z=H@np.asarray(Y,float);p=Z.shape[1]
    out=[]
    for hl in HL:
        a=0 if hl is None else math.log(2)/hl
        K=H@(-D/2 if not a else np.expm1(-a*D)/(2*a))@H.T
        K=(K+K.T)/2
        try:L=np.linalg.cholesky(K)
        except np.linalg.LinAlgError:return None
        R=solve_triangular(L,Z,lower=True,check_finite=False);S=R.T@R
        out.append({'S':S,'ld':2*float(np.log(np.diag(L)).sum()),'df':n-1})
    return out
def add_stats(array):
    return [{'S':sum((r[k]['S'] for r in array),np.zeros_like(array[0][k]['S'])),'ld':sum(r[k]['ld'] for r in array),'df':sum(r[k]['df'] for r in array)} for k in range(len(HL))]
def logscore(s,M):
    p=M.shape[0];sign,ld=np.linalg.slogdet(M)
    if sign<=0:return None
    return float(-.5*(p*s['ld']+s['df']*(p*math.log(2*math.pi)+ld)+np.trace(np.linalg.solve(M,s['S']))))
def score_profile(A):
    out=[]
    for x,h in zip(A,HL):
        M=x['S']/x['df'];ll=logscore(x,M)
        out.append({'half_life_Ma':h,'df':x['df'],'covariance_crossproduct':x['S'].tolist(),'logdet_contrast_covariance_sum':x['ld'],'loglik':ll})
    return out
def select(A):
    p=score_profile(A);valid=[i for i,x in enumerate(p) if x['loglik'] is not None]
    return max(valid,key=lambda i:p[i]['loglik']) if valid else None
def profile(q,stat):
    # Entire fixed panel aggregate summaries only, no per-island or per-genus matrices exported.
    A=add_stats([stat[k] for k in q['stat_key']]);pr=score_profile(A)
    k=select(A);bm=pr[0]['loglik']
    # Train-only alpha and full multivariate rate covariance, fixed outcome-blind spatial folds.
    counts=q.groupby('block').island_id.nunique();assign={};load=[0]*5
    for b in sorted(counts.index,key=lambda b:(-counts[b],str(b))):
        i=int(np.argmin(load));assign[b]=i;load[i]+=int(counts[b])
    fo=q.block.map(assign);diff=[];half=[]
    for i in range(5):
        train=q[fo.ne(i)];test=q[fo.eq(i)]
        if len(train)<100 or len(test)<10 or test.island_id.nunique()<3:continue
        at=add_stats([stat[k0] for k0 in train.stat_key]);av=add_stats([stat[k0] for k0 in test.stat_key])
        best=select(at)
        if best is None:continue
        lb=logscore(av[0],at[0]['S']/at[0]['df']);lo=logscore(av[best],at[best]['S']/at[best]['df'])
        if lb is not None and lo is not None:
            diff.append((lo-lb)/av[0]['df']);half.append(HL[best])
    # Composite likelihood; do not report classical AIC p, observations repeat.
    return {'n_units':len(q),'common_alpha_profile':pr,'selected_half_life_Ma':None if k is None else HL[k],'selected_model':'unestimable' if k is None else 'BM' if k==0 else 'OU','composite_loglik_gain_vs_BM':None if k is None or bm is None else pr[k]['loglik']-bm,'held_spatial_folds':len(diff),'held_logscore_gain_per_contrast_mean':float(np.mean(diff)) if diff else None,'held_positive_folds':int(sum(x>0 for x in diff)),'train_selected_half_life_counts':dict(collections.Counter('BM' if h is None else str(h) for h in half))}
def rate(x):
    return float(np.trace(x['S'])/(x['df']*len(x['S'])))
def lograte(x):return np.log1p(np.array(x)/RATE_SCALE)
def strict_clades(t,s,known,g):
    # Only fully represented descendant tips of the original molecular tree, all
    # exact recorded native+endemic names, no native records on other ledger islands.
    # This is conservative "candidate" evidence, not confirmation of colonization.
    native=s[s.origin_status.eq('native')];occ=native.groupby('species').island_id.nunique()
    e=known[known.is_endemic.eq(1)&known.species.isin(t.byname)].copy()
    e=e[e.species.map(occ).eq(1)]
    rec=[];n0=0
    for (i,g0),d in e.groupby(KEYS,sort=False):
        if len(d)<3:continue
        n0+=1;counts=collections.Counter()
        for nm in d.species:
            counts.update(t.ancestors(t.byname[nm]))
        viable={u for u,c in counts.items() if c>=3 and c==t.ntips[u]}
        maximal=[u for u in viable if not any(k in viable for k in t.ancestors(u)[1:])]
        for u in maximal:
            n=int(t.ntips[u]);L=float(t.sub_length[u]);age=t.root_age-t.depth[u]
            if age<=.01 or L<=0 or t.nonbinary[u]>0:continue
            rec.append((i,g0,n,age,L,(n-2)/L))
    d=pd.DataFrame(rec,columns=['island_id','genus','n','crown_age','exposure','yule'])
    out={'eligible_endemic_species_island_rows':len(e),'candidate_genus_island_groups_ge3':n0,'candidate_clades':len(d),'islands':int(d.island_id.nunique()),'genera':int(d.genus.nunique()),'sampled_endemic_tips':int(d.n.sum()),'known_full_global_descendant_tip_gate':True,'single_island_native_ledger_gate':True,'binary_gate':True}
    if len(d):out.update(yule_median_per_Ma=float(d.yule.median()),crown_age_median_Ma=float(d.crown_age.median()),yule_min=float(d.yule.min()),yule_max=float(d.yule.max()))
    # No relaxed driver gate. A sampling-complete, extant crown pure-birth fit
    # conditional on two crown branches, no extinction, dates not arrival times.
    out['driver_support']='insufficient for global rate regression' if len(d)<200 or d.island_id.nunique()<30 or d.genus.nunique()<20 else 'requires clade-level model with coverage/unobserved-species audit'
    return out
def coverage(base,tips):
    return {k:{'rows':len(d),'tree_matched':int(d.species.isin(tips).sum()),'unique_species':int(d.species.nunique()),'tree_matched_unique_species':int(d[d.species.isin(tips)].species.nunique())} for k,d in [('endemic',base[base.is_endemic.eq(1)]),('other_native',base[base.is_endemic.eq(0)])]}
def build(t,base,common,axis,trait,ctx,op,env,xs):
    z=base[base.species.isin(common)].copy()
    if trait is not None:z=z.merge(trait[['value','refs']],left_on='species',right_index=True,how='inner',validate='many_to_one')
    z=z.merge(op,on='island_id',validate='many_to_one')
    nx=base.groupby(KEYS).size();nt=base[base.species.isin(common)].groupby(KEYS).size()
    rec=[];stats={};audit=collections.Counter()
    for (i,g),d in z.groupby(KEYS,sort=False):
        if len(d)<3:audit['lt3']+=1;continue
        d=d.sort_values('species');ids=[t.byname[n] for n in d.species]
        D,age,L,u=t.matrix(ids);n=len(ids)
        if age<=MIN_TIP_DISTANCE or np.min(D[np.triu_indices(n,1)])<MIN_TIP_DISTANCE or L<=0:audit['short_divergence_excluded']+=1;continue
        Y=d[env].to_numpy(float);V=float(d.raster_V.iloc[0])
        M={'climate':contrast_stats(D,Y),'climate_relative':contrast_stats(D,Y/np.sqrt(2*V))}
        if trait is not None:M['functional']=contrast_stats(D,d[['value']].to_numpy(float))
        if any(x is None for x in M.values()):audit['singular_covariance']+=1;continue
        k=len(rec);stats[k]=M
        # For a selected subtree n-1 coalescences / sum of retained branches;
        # only an exposure-normalized sampled lineage-density proxy.
        rr={'island_id':i,'genus':g,'stat_key':k,'n_species':n,'endemic_n_matched':int(d.is_endemic.sum()),'endemic':float(np.log1p(d.is_endemic.sum())),'split_density':float(np.log((n-1)/L)),'crown_age':float(np.log(age)),'mean_log_cells':float(np.log(d.n_cells).mean()),'tree_coverage':float(nt.loc[(i,g)]/nx.loc[(i,g)]),'trait_coverage':float(n/nt.loc[(i,g)]),'log_n_species':float(np.log(n))}
        if trait is not None:rr['log_trait_refs']=float(np.log1p(d.refs).mean())
        for outcome,m in M.items():
            rr[outcome+'_BM']=float(lograte(rate(m[0])));rr[outcome+'_OU10']=float(lograte(rate(m[FIX])))
        rec.append(rr)
    if not rec:return pd.DataFrame(),{},dict(audit)
    q=pd.DataFrame(rec).merge(ctx,on=KEYS,validate='one_to_one')
    return q,stats,dict(audit)
def fitpanel(t,base,common,axis,trait,ctx,op,env,xs,groups,edges,links):
    q,st,audit=build(t,base,common,axis,trait,ctx,op,env,xs)
    if q.empty:return {'audit':audit,'model':None}
    extra=['tree_coverage']+(['trait_coverage','log_trait_refs'] if trait is not None else [])
    extra=[k for k in extra if q[k].nunique()>1]
    xx=xs+extra
    outcomes=['climate','climate_relative']+(['functional'] if trait is not None else [])
    ys=['endemic','split_density']+[o+'_'+m for o in outcomes for m in ['BM','OU10']]
    q=v.clean(q,ys,xx)
    if q.empty:return {'audit':audit,'model':None}
    out={'audit':audit,'model':model(q,ys,xx,groups,True),'profiles':{o:profile(q,{k:x[o] for k,x in st.items()}) for o in outcomes},'count_conditioned_sensitivity':model(q,ys,xx+['log_n_species'],groups,False),'biotic':[]}
    # Strict historical match, not inferred geological oceanicity.
    if links is not None:
        z=q.merge(links,on='island_id',validate='many_to_one');out['historical_no_LGM']=model(z[z.no_lgm_connection.eq(1)],ys,xx,groups,False)
    for relation,e in edges.items():
        if e.empty:continue
        context=f.context(e,q)
        if context.empty:continue
        for typ in ['rarefied20']:
            z=q.merge(context,on=KEYS,validate='one_to_one');z['observed_'+relation]=z[typ]
            if z.empty:continue
            effect='observed_'+relation;eff=[k for k in f.EFF if z[k].nunique()>1]
            zz=v.clean(z,ys,xx+eff+[effect])
            out['biotic'].append({'relation':relation,'metric':typ,'baseline':model(zz,ys,xx+eff,groups,True),'extended':model(zz,ys,xx+eff+[effect],{**groups,relation+'_observed':[effect]},True)})
    return out
def main(a):
    trees,receipt=load(a.trees);s,known,c,T,g=f.load_public_own(a);panels,_,_=load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=j.build(cent,m['env'],c,(),3);q=f.attach(q,g,s,T['reported'])
    xs=[k for z in v.GROUPS.values() for k in z]+v.BASE
    q=v.clean(q,['endemic','raw','excess'],xs);assert len(q)==1858 and q.n_species.sum()==10132 and q.endemic_n_matched.sum()==622
    base=cent.merge(q[KEYS],on=KEYS,validate='many_to_one')
    ctx=q[KEYS+['block','group']+[x for x in xs if x!='mean_log_cells']].copy()
    op,rr=ra.opportunity(a,m['sd']);D,aud,_=gift.source(a,known)
    native,known_sources,receipts=f.read_sources(a,s)
    eds={'flower':f.edges([d for k,d in known_sources.items() if k!='nonflower'],'flower'),'plant_consumption':f.edges(known_sources['nonflower'],'plant_consumption')}
    links=pd.read_csv(a.past_match,dtype={'island_id':str});assert len(links)==4526 and links.island_id.is_unique
    common=set(trees['GBOTB.tre'].byname)&set(trees['GBMB.tre'].byname)
    out={'scope':'Frozen v157/v159.1 documented native carrier, exact original molecular tip binomials common to GBOTB and GBMB. BM and stationary OU multivariate contrast diffusion; climate values are observed local occurrence centroids, functional values global reported species traits, not reconstructed fundamental niche. Mean standardized diffusion, log1p transform with fixed scale .01 variance/Ma. Fixed OU half life 10Ma for driver regression; common alpha profile and train-only held-block composite contrast scores, not independent likelihood test. Tree branching density (n-1)/lineage exposure is a sampled coalescence proxy, not net diversification or geographic speciation; strict candidate endemic clades conditional pure birth reported separately. Group minimum 3 tips, all sampled pair divergence >=.01Ma, no repair or missing-species graft; genus FE and equal island weights, two-way spatial/genus intervals. No island origin or founding age inferred.','tree_receipt':receipt,'tree_taxonomy':{k:t.taxonomy_audit for k,t in trees.items()},'common_exact_binomials':len(common),'ledger_coverage':coverage(known,common),'reference_coverage':coverage(base,common),'reference':{'rows':1858,'species_island_rows':10132,'endemic_rows':622},'raster':rr,'gift_audit':aud,'half_life_grid_Ma':HL,'fixed_OU_half_life_Ma':10.,'strict_clades':{},'panels':[]}
    for name,t in trees.items():
        out['strict_clades'][name]=strict_clades(t,s,known,g)
        for axis,tr in [('coordinate_only',None),('height_max',D['height_max']),('seed_mass_mean',D['seed_mass_mean']),('SLA_mean',D['SLA_mean'])]:
            # Species-wide log trait z-scale anchored across the source species, not fitted outcomes by island.
            if tr is not None:
                tr=tr.copy();mu=tr.value.mean();sd=tr.value.std(ddof=0);assert sd>0;tr['value']=(tr.value-mu)/sd
            if name=='GBMB.tre' and axis=='SLA_mean':continue
            res=fitpanel(t,base,common,axis,tr,ctx,op,m['env'],xs,v.GROUPS,eds if name=='GBOTB.tre' else {},links if name=='GBOTB.tre' else None)
            out['panels'].append({'tree':name,'axis':axis,**res})
            print(name,axis,res['model']['support'] if res.get('model') else None,flush=True)
            pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
def selftest():
    tree_test();D=np.array([[0,2,6],[2,0,6],[6,6,0]],float);Y=np.array([[1.],[2.],[3.]])
    s=contrast_stats(D,Y)
    H=helmert(3,full=False);C=H@(-D/2)@H.T;Z=H@Y
    assert np.allclose(s[0]['S'],Z.T@np.linalg.solve(C,Z))
    assert np.allclose(contrast_stats(D,Y*2)[0]['S'],4*s[0]['S'])
    a=add_stats([s,s]);assert np.allclose(a[0]['S'],2*s[0]['S']) and a[0]['df']==4
    assert np.isfinite(score_profile(a)[0]['loglik']) and rate(s[0])>0
    print('PASS exact BM and OU contrast profiles, scale and multivariate sufficient statistics')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['status','traits','geo','raster','raster-archive','effort','key','sealed-zip','recovery-zip','gift','trees','flower','flower-receipt','eu','eu-receipt','wol','wol-receipt','nonflower','nonflower-receipt','past-match','output']:p.add_argument('--'+k)
    a=p.parse_args();selftest()
    if not a.selftest:main(a)
