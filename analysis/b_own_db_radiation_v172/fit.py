"""Matched macro comparisons of reconstructed range event densities and BM/OU contrasts."""
import argparse,collections,json,pathlib,pickle,sys,importlib.util
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('v169_fit',ROOT/'b_own_db_radiation_v169'/'fit.py');v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
A=v.A;FD=v.FD
v.BASE_TARGETS=list(v.BASE_TARGETS)+['area','log_n_islands']
G=['area','outer_gap','inner_gap','within_relief','within_fragment','within_climate','abs_lat','effort','survey_coverage','island_coverage','status_coverage','dem_coverage','clim_coverage','tree_coverage','log_native_other','log_n_islands']+[f'climate_pc{i}' for i in range(1,5)]
B=[A,'rank_all_log_species','rank_all_AF_supplied','rank_all_both_supplied','rank_all_SFL_supplied',FD,'fd_log_links','fd_log_plants','fd_classified_fraction','fd_log_studies','fd_log_visitors']
Y=['entry_rate','movement_rate','split_rate']
P=[('split_rate','entry_rate'),('movement_rate','entry_rate'),('split_rate','movement_rate')]
C=['log_entry','log_local_gains','log_regional_split','log_local_tips','log_endemics']
CP=[('log_regional_split','log_entry'),('log_local_gains','log_entry'),('log_endemics','log_local_tips')]
HL=[None,1.,2.,5.,10.,20.,50.,100.,200.]
def ready(d):
    assert np.allclose(d.local_tips,d.n_species)
    assert (d.local_time>0).all() and (d.total_time>d.local_time).all()
    for k,x,den in [('entry_rate','entry',d.total_time-d.local_time),('movement_rate','local_gains',d.local_time),('split_rate','regional_split',d.local_time)]:d[k]=np.log1p(d[x].clip(lower=0)/den/.01)
    for k,x in zip(C,['entry','local_gains','regional_split','local_tips','endemic_n_matched']):d[k]=np.log1p(d[x].clip(lower=0))
    d['log_n_islands']=np.log(d.n_islands);d['log_n_species']=np.log(d.n_species)
    return d
def agg(ids,stats,axis):
    a=[]
    for j,h in enumerate(HL):
        x=[stats[i][axis][j] for i in ids]
        dim=len(x[0]['S']);a.append({'half_life_Ma':h,'dimension':dim,'df':int(sum(z['df'] for z in x)),'trace':float(sum(np.trace(z['S']) for z in x)),'logdet':float(sum(z['ld'] for z in x))})
    return a
def ll(x,sigma):
    m=x['dimension'];n=x['df']
    return -.5*(m*x['logdet']+n*m*(np.log(2*np.pi)+np.log(sigma))+x['trace']/sigma)
def profile(q,stats,axis):
    a=agg(q.stat_key,stats,axis)
    for x in a:
        x['sigma2']=x['trace']/(x['df']*x['dimension'])
        x['loglik']=float(ll(x,x['sigma2'])) if x['sigma2']>0 else None
    ok=[i for i,x in enumerate(a) if x['loglik'] is not None]
    if not ok:return {'rows':len(q),'grid':a,'selected':'unestimable','folds':[]}
    best=max(ok,key=lambda i:a[i]['loglik'])
    counts=q.groupby('block').island_id.nunique();loads=[0]*5;assign={}
    for key in sorted(counts.index,key=lambda k:(-counts[k],str(k))):
        j=int(np.argmin(loads));assign[key]=j;loads[j]+=int(counts[key])
    f=q.block.map(assign);folds=[]
    for j in range(5):
        tr=q[f.ne(j)];te=q[f.eq(j)]
        if len(tr)<50 or len(te)<10:continue
        at=agg(tr.stat_key,stats,axis);av=agg(te.stat_key,stats,axis)
        ss=[x['trace']/(x['df']*x['dimension']) for x in at]
        val=[float(ll(x,s)) if s>0 else -np.inf for x,s in zip(at,ss)];k=int(np.argmax(val))
        if ss[0]<=0 or ss[k]<=0:continue
        folds.append({'train_rows':len(tr),'test_rows':len(te),'selected_half_life':HL[k],'gain_per_contrast':float((ll(av[k],ss[k])-ll(av[0],ss[0]))/av[k]['df'])})
    return {'rows':len(q),'regions':int(q.island_id.nunique()),'grid':a,'selected':'BM' if best==0 else 'OU','half_life':HL[best],'gain_vs_BM':a[best]['loglik']-a[0]['loglik'],'folds':folds}
def main(p,out,wait_functional=False):
    d=ready(pd.read_csv(p/'v172_ranges/recon.csv.gz'));m=ready(pd.read_csv(p/'v172_matched/recon.csv.gz'))
    with open(p/'v172_matched/stats.pkl','rb') as f:stats=pickle.load(f)
    result={'scope':'Exact factorial multi-area binary CTMC endpoint range model; conditional empty local root. Observed local presences retained simultaneously; unrecorded surveyed islands provisional absence; unknown-absence sensitivity; local-source gains are endpoint gains on branches starting with at least one local island, not proven migration source. Entry/exit are regional occupancy transitions; inferred regional splits divided by integrated posterior local lineage exposure, not net speciation. Fixed gain/loss sensitivities, no range dependence of transitions. BM and stationary OU phylogenetic contrast diffusion of matched observed climate centroids and continuous source traits; partner Hellinger guild incidence contrast is exploratory, not actual continuous trait process. Equal-region weighted genus FE and two-way spatial/genus clusters. Projected nonfocal interactions, not local experiments.','range_receipt':json.loads((p/'v172_ranges/receipt.json').read_text()),'matched_receipt':json.loads((p/'v172_matched/receipt.json').read_text()),'matched_source':json.loads((p/'v172_matched/source_receipt.json').read_text()),'profiles':[],'panels':[]}
    def add(axis,protocol,q,x,y,pairs,interact=False,cv=False):
        q=v.clean(q,x+y);x=[k for k in x if q[k].nunique()>1]
        if interact and A in x:q,x=v.build(q,x,assay=A)
        dropped=[]
        if len(q)>=200 and q.island_id.nunique()>=15 and q.block.nunique()>=15:
            try:
                mat,_,_,_,_=v.prepare(q,x,y);X=mat[:,:len(x)];keep=[]
                for i,name in enumerate(x):
                    cand=X[:,keep+[i]]
                    if np.linalg.matrix_rank(cand,tol=np.linalg.norm(cand,ord=2)*1e-10)>len(keep):keep.append(i)
                    else:dropped.append(name)
                x=[x[i] for i in keep]
            except AssertionError:pass
        # Constant responses, e.g. no strict endemics, are insufficient, not repaired.
        if any(q[k].nunique()<2 for k in y):f={'status':'constant or absent responses','support':v.support(q)}
        else:f=v.model(q,x,y,pairs,assay=A if A in x else None,cv=cv)
        for typ in (False,True):
            ts=[z for z in f.get('tests',[]) if (' minus ' in z['response'])==typ and 'p' in z];h=0
            for j,z in enumerate(sorted(ts,key=lambda z:z['p'])):
                h=max(h,min(1,(len(ts)-j)*z['p']));z['p_holm_panel']=h
        result['panels'].append({'axis':axis,'protocol':protocol,'dropped_collinear':dropped,'fit':f})
        print(axis,protocol,f['status'],f['support'],flush=True)
    for axis,q in d.groupby('protocol'):
        add(axis,'geography_rates',q,G,Y,P)
        if axis in ['range250','range500']:
            add(axis,'geography_counts',q,G,C,CP)
            add(axis,'remote_rates',q[q.outer_gap.ge(np.log1p(300))],G,Y,P)
            add(axis,'multi_island_rates',q[q.occupied_islands.gt(1)],G,Y,P)
            add(axis,'well_surveyed_rates',q[q.island_coverage.ge(.5)],G,Y,P)
            qq=v.clean(q,G+B+Y);add(axis,'matched_geography_rates',qq,G,Y,P)
            add(axis,'joint_rank_fd_rates',qq,G+B,Y,P,interact=True,cv=True)
    for axis,q in m.groupby('protocol'):
        functional=q.axis.iloc[0]!='coordinate_only';x=G+['coordinate_coverage','crown_age']+(['trait_coverage','log_trait_refs'] if functional else [])
        y=Y+['climate_BM','climate_OU10']+(['functional_BM','functional_OU10'] if functional else [])
        pairs=P+[(a,b) for a in Y for b in y[3:]]+([('climate_BM','functional_BM'),('climate_OU10','functional_OU10')] if functional else [])
        add(axis,'geography_matched_rates',q,x,y,pairs)
        qq=v.clean(q,x+B+y);add(axis,'matched_geography_biotic',qq,x,y,pairs)
        add(axis,'joint_rank_fd_rates',qq,x+B,y,pairs,interact=True,cv=False)
        if q.axis.iloc[0]=='coordinate_only':
            yy=Y+['climate_relative_BM','climate_relative_OU10','climate_absolute']
            add(axis,'relative_and_absolute',q,x,yy,P+[(a,b) for a in Y for b in yy[3:]])
            add(axis,'count_conditioned',q,x+['log_n_species'],y,pairs)
            add(axis,'well_surveyed',q[q.island_coverage.ge(.5)],x,y,pairs)
        if len(q):
            for a in ['climate']+(['functional'] if functional else []):
                result['profiles'].append({'axis':axis,'outcome':a,'profile':profile(q,stats,a)})
    # Additional broad functional-only rosters: this expands geographic support without
    # falsely comparing climate rates from different species in the same regression.
    dest=p/'v172_functional'
    out.write_text(json.dumps(result,allow_nan=False,separators=(',',':')))
    if wait_functional:
        import time
        for _ in range(120):
            if (dest/'receipt.json').exists():break
            time.sleep(5)
        else:raise RuntimeError('functional-only replay not complete; base results saved')
    if (dest/'receipt.json').exists():
        ff=ready(pd.read_csv(dest/'recon.csv.gz'))
        with open(dest/'stats.pkl','rb') as fh:fstats=pickle.load(fh)
        result['functional_receipt']=json.loads((dest/'receipt.json').read_text())
        result['functional_source']=json.loads((dest/'source_receipt.json').read_text())
        for axis,q in ff.groupby('protocol'):
            x=G+['crown_age','trait_coverage','log_trait_refs'];y=Y+['functional_BM','functional_OU10']
            pairs=P+[(a,b) for a in Y for b in y[3:]]
            add(axis,'geography_functional_rates',q,x,y,pairs)
            qq=v.clean(q,x+B+y);add(axis,'matched_geography_biotic',qq,x,y,pairs)
            add(axis,'joint_rank_fd_rates',qq,x+B,y,pairs,interact=True)
            result['profiles'].append({'axis':axis,'outcome':'functional','profile':profile(q,fstats,'functional')})
    out.write_text(json.dumps(result,allow_nan=False,separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',type=pathlib.Path,required=True);p.add_argument('--output',type=pathlib.Path,required=True);p.add_argument('--wait-functional',action='store_true');a=p.parse_args();main(a.private,a.output,a.wait_functional)
