"""Distinguish OU from BM+independent tip variation and white noise.
Pooled whole-panel contrast sufficient stats, 5 held-block profile-family
selection using training only (same species may recur in held islands).
"""
import argparse,json,math,pathlib,sys,collections
import numpy as np,pandas as pd
from scipy.linalg import helmert,solve_triangular
import rates as r
# The first 9 exactly replicate v160; short OU half-lives, BM+tip variance
# ratio tau in My, and no phylogenetic dependence as separate alternatives.
C=[('BM',None)]+[('OU',x) for x in r.HL[1:]]+[('OU',x) for x in [.05,.1,.25,.5]]+[('BM_tip',x) for x in [.01,.1,.5,1.,5.,10.,50.,100.]]+[('WN',None)]
def stats(D,Y):
    n=len(D);H=helmert(n,full=False);Z=H@Y;I=np.eye(n-1);B=H@(-D/2)@H.T;out=[]
    for family,h in C:
        if family=='BM':K=B
        elif family=='OU':
            a=math.log(2)/h;K=H@(np.expm1(-a*D)/(2*a))@H.T
        elif family=='BM_tip':K=B+h*I
        else:K=I
        try:L=np.linalg.cholesky((K+K.T)/2)
        except np.linalg.LinAlgError:return None
        A=solve_triangular(L,Z,lower=True,check_finite=False)
        out.append({'S':A.T@A,'ld':float(2*np.log(np.diag(L)).sum()),'df':n-1})
    return out
def sums(x):
    return [{'S':sum((a[k]['S'] for a in x),np.zeros_like(x[0][k]['S'])),'ld':sum(a[k]['ld'] for a in x),'df':sum(a[k]['df'] for a in x)} for k in range(len(C))]
def select(A,fam):
    scores=[r.logscore(x,x['S']/x['df']) if family==fam else None for x,(family,h) in zip(A,C)]
    valid=[k for k,z in enumerate(scores) if z is not None]
    return max(valid,key=lambda k:scores[k]) if valid else None
def evaluate(q,st):
    A=sums([st[k] for k in q.stat_key])
    records=[{'family':f,'parameter':h,'df':x['df'],'covariance_crossproduct':x['S'].tolist(),'logdet_contrast_covariance_sum':x['ld'],'loglik':r.logscore(x,x['S']/x['df'])} for x,(f,h) in zip(A,C)]
    fam=['BM','OU','BM_tip','WN'];full={}
    for f in fam:
        k=select(A,f);full[f]=None if k is None else {'parameter':C[k][1],'loglik':records[k]['loglik']}
    cnt=q.groupby('block').island_id.nunique();assign={};loads=[0]*5
    for b in sorted(cnt.index,key=lambda b:(-cnt[b],str(b))):
        i=int(np.argmin(loads));assign[b]=i;loads[i]+=int(cnt[b])
    fo=q.block.map(assign);gains=collections.defaultdict(list);sel=collections.defaultdict(collections.Counter)
    for i in range(5):
        train=q[fo.ne(i)];test=q[fo.eq(i)]
        if len(train)<100 or len(test)<10 or test.island_id.nunique()<3:continue
        at=sums([st[k] for k in train.stat_key]);av=sums([st[k] for k in test.stat_key]);ll={}
        for f in fam:
            k=select(at,f)
            if k is None:continue
            v=r.logscore(av[k],at[k]['S']/at[k]['df'])
            if v is not None:ll[f]=v/av[k]['df'];sel[f][str(C[k][1])]+=1
        for f in fam:
            if f in ll and 'BM'in ll:gains[f+'_minus_BM'].append(ll[f]-ll['BM'])
            if f=='OU' and f in ll and 'WN'in ll:gains['OU_minus_WN'].append(ll[f]-ll['WN'])
            if f=='OU' and f in ll and 'BM_tip'in ll:gains['OU_minus_BM_tip'].append(ll[f]-ll['BM_tip'])
    return {'units':len(q),'profile':records,'best_full_by_family':full,'held_composite_gain':{k:{'folds':len(z),'mean_per_contrast':float(np.mean(z)),'positive_folds':int(sum(v>0 for v in z)),'min':min(z),'max':max(z)} for k,z in gains.items()},'held_train_selected_parameters':{k:dict(v) for k,v in sel.items()}}
def main(a):
    trees,_=r.load(a.trees);s,known,c,T,g=r.f.load_public_own(a);panels,_,_=r.load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=r.j.build(cent,m['env'],c,(),3);q=r.f.attach(q,g,s,T['reported'])
    xs=[k for z in r.v.GROUPS.values() for k in z]+r.v.BASE
    q=r.v.clean(q,['endemic','raw','excess'],xs);assert len(q)==1858 and q.n_species.sum()==10132 and q.endemic_n_matched.sum()==622
    base=cent.merge(q[r.KEYS],on=r.KEYS,validate='many_to_one')
    ctx=q[r.KEYS+['block','group']+[x for x in xs if x!='mean_log_cells']].copy();op,_=r.ra.opportunity(a,m['sd']);D,aud,_=r.gift.source(a,known)
    common=set(trees['GBOTB.tre'].byname)&set(trees['GBMB.tre'].byname)
    # Same support as primary v160. The fixed OU10 index is unchanged.
    r.contrast_stats=stats
    out={'scope':'Same GBOTB molecular-tip, genus-island carriers as v160. OU short half-life grid and independent tip variation alternatives. BM_tip covariance = BM + tau*I, tau (Ma) ratio of independent tip variance to diffusion; WN independent tip variation, no evolutionary rate parameter. All likelihoods composite; spatial held blocks train-only but related species may repeat between blocks. No inference of selection or measurement noise causation from model preference.','candidate_families':C,'panels':[]}
    for axis,tr in [('coordinate_only',None),('height_max',D['height_max']),('seed_mass_mean',D['seed_mass_mean'])]:
        if tr is not None:
            tr=tr.copy();tr['value']=(tr.value-tr.value.mean())/tr.value.std(ddof=0)
        d,st,au=r.build(trees['GBOTB.tre'],base,common,axis,tr,ctx,op,m['env'],xs)
        extra=['tree_coverage']+(['trait_coverage','log_trait_refs'] if tr is not None else [])
        xx=xs+[k for k in extra if d[k].nunique()>1]
        oo=['climate','climate_relative']+(['functional'] if tr is not None else [])
        ys=['endemic','split_density']+[o+'_'+m for o in oo for m in ['BM','OU10']]
        d=r.v.clean(d,ys,xx)
        res={'axis':axis,'rows':len(d),'islands':int(d.island_id.nunique()),'endemic_rows':int(d.endemic_n_matched.sum()),'profiles':{o:evaluate(d,{k:a[o] for k,a in st.items()}) for o in oo}}
        out['panels'].append(res)
        print(axis,len(d),{o:(x['best_full_by_family'],x['held_composite_gain']) for o,x in res['profiles'].items()},flush=True)
        pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
def selftest():
    d=np.array([[0,2,6],[2,0,6],[6,6,0]],float);y=np.array([[1.],[2.],[3.]])
    x=stats(d,y);q=r.contrast_stats(d,y)
    assert all(np.allclose(a['S'],b['S']) for a,b in zip(x[:9],q))
    H=helmert(3,full=False);assert np.allclose(x[-1]['S'],(H@y).T@(H@y))
    assert all(np.isfinite(a['ld']) for a in x)
    print('PASS OU short half-life, BM+tip and independent variance likelihood arithmetic')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['status','traits','geo','raster','raster-archive','effort','key','sealed-zip','recovery-zip','gift','trees','output']:p.add_argument('--'+k)
    a=p.parse_args();selftest()
    if not a.selftest:main(a)
