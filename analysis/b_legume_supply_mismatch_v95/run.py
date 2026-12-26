"""v95: external visitor morphology vs published island bee checklist.
Aggregate-only outputs. Recorded flora, not biological absences or observed pollen service.
"""
import argparse, json, os, sys, importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

def log(s,x): print(s,json.dumps(x,allow_nan=False),flush=True)
def profile(fd):
    fd=fd.resolve(); cwd=Path.cwd(); os.chdir(fd);sys.path.insert(0,str(fd/'scripts'))
    try:
        source=Path('scripts/fabaceae_force_targeted_bridge.py').read_text()
        marker='# Whole keel/wing estimates from PROTA'
        assert source.count(marker)==1
        a={'__name__':'__main__','__file__':'scripts/fabaceae_force_targeted_bridge.py'}
        exec(compile(source.split(marker)[0],str(fd/'scripts/fabaceae_force_targeted_bridge.py'),'exec'),a)
        ns=a['n']['ns'];names=ns['names'];sites=ns['sites'];mp=ns['mp'];sy=ns['sy']
        traits={k:float(v) for k,v in ns['traits'].items() if np.isfinite(v)}
        mouth={k:float(np.log2(v)) for k,v in a['newmouth'].items() if np.isfinite(v) and v>0}
        fixed=[];ex={'bombus','lasioglossum','apis','megachile'};bs=set(ns['bs'])
        for w,pl in sites.items():
            if len(pl)<5 or len(set().union(*pl.values()))<5:continue
            q={p:set(a)&bs for p,a in pl.items() if any(names[i].split()[0] not in ex for i in set(a)&bs)}
            for p,aa in q.items():
                if p in sy:fixed.append((p,mp[w[0]],w,sorted(names[i] for i in aa)))
        assert len(fixed)>100
        # Source-balanced site-level weights, not raw visit abundance or independent study counts.
        out={}
        for mode in ('size','joint'):
            carrier={k:np.array([v] if mode=='size' else [v,mouth[k]]) for k,v in traits.items() if mode=='size' or k in mouth}
            by={}
            for p,s,w,bb in fixed:
                q=[b for b in bb if b in carrier]
                if not q or len(q)<.5*len(bb):continue
                by.setdefault(p,{}).setdefault(s,[]).append(q)
            prof={}
            for p,src in by.items():
                if len(src)<2 or sum(map(len,src.values()))<3:continue
                weight={}
                for ss in src.values():
                    for bb in ss:
                        for b in bb:weight[b]=weight.get(b,0)+1/len(src)/len(ss)/len(bb)
                vv=np.array([carrier[k] for k in weight]);ww=np.array(list(weight.values()))
                assert np.isclose(ww.sum(),1)
                prof[p]=(vv,ww,int(sy[p]))
            out[mode]=(carrier,prof)
        return out
    finally:
        os.chdir(cwd);sys.path.remove(str(fd/'scripts'))

def match_supply(island,geo,work):
    sys.path.insert(0,str(island.resolve()/'scripts'))
    import marshall_bee_flora_overlap as m
    import marshall_bee_functional_intake as intake
    import geopandas as gpd,requests
    assert m.digest(geo)=='08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7'
    work.mkdir(parents=True,exist_ok=True)
    r=requests.get(m.URL,timeout=(30,60));r.raise_for_status();j=r.json()
    assert str(j['id'])=='23222636' and j['doi']==m.DOI
    f=next(x for x in j['files'] if x['key']=='Data.zip')
    z=work/'Data.zip';m.get(f['links']['self'],z,300_000_000);assert m.digest(z)==m.DATA_SHA
    m.extract(z,work/'data');root=work/'data'/'Data'
    g=gpd.read_file(root/'islands.shp');c,_=m.read_public_csv(root/'islandspecieslist.csv');tab,_=m.read_public_csv(root/'model_table.csv')
    assert (len(g),len(c),len(tab))==(309,11424,305)
    tab,au=m.audit_tables(g,c,tab);assert au['model_eligible']==289
    ge=pd.read_csv(geo,dtype={'island_id':str,'spatial_block':str})
    gd=work/'gshhg';gd.mkdir(exist_ok=True);target,ta=m.polygons(ge,gd)
    assert ta['exact_polygon_ids']==8264
    q=m.pairs(g,target);assert len(q)==468
    z=m.strict_unique(q,.9,g).merge(tab[tab.model_eligible][['sid','FinalRichNat','n_records','Cov','coverage_adj']],on='sid',validate='one_to_one')
    assert len(z)==225
    z=z.merge(ge,on='island_id',validate='one_to_one')
    ans={}
    for uncertain in (False,True):
        pp,cc=intake.named_pairs(c,uncertain)
        d=z.merge(cc[['sid','listed_total']],on='sid',validate='one_to_one')
        d=d[d.FinalRichNat.gt(0)&d.listed_total.eq(d.FinalRichNat)&d.Cov.ge(.5)&d.n_records.ge(10)].copy()
        ans[uncertain]=(d,pp.groupby('sid').taxon.agg(list).to_dict())
    return ans

def metrics(v,w,supply,tol):
    # Fraction of external visitor trait weight lacking a measured close candidate.
    # No implication that an unmatched bee is actually absent.
    gap=np.max(np.abs(v[:,None,:]-supply[None,:,:]),axis=2).min(axis=1)
    return float(w@(gap>tol)),float(w@gap)

def demean(A,groups):
    A=A.copy().astype(float)
    for step in range(1000):
        old=A.copy()
        for g in groups:
            _,i=np.unique(g,return_inverse=True);n=np.bincount(i)
            for k in range(A.shape[1]): A[:,k]-=(np.bincount(i,weights=A[:,k])/n)[i]
        if np.max(np.abs(A-old))<1e-9:return A
    raise RuntimeError('FE demeaning did not converge')
def fit(d,cols):
    y=d.record.to_numpy(float);X=d[cols].to_numpy(float)
    z=demean(np.column_stack([y,X]),[d.acc.to_numpy(),d.island_id.to_numpy()])
    y=z[:,0];X=z[:,1:]
    sd=X.std(0)
    if np.any(sd<1e-9):return {'status':'constant_after_FE'}
    X=X/sd
    if np.linalg.matrix_rank(X)<X.shape[1] or np.linalg.cond(X)>100:return {'status':'rank_or_condition'}
    inv=np.linalg.inv(X.T@X);b=inv@X.T@y;e=y-X@b
    def cov(g):
        _,i=np.unique(g,return_inverse=True);ng=int(i.max()+1)
        z=np.column_stack([np.bincount(i,weights=e*X[:,k]) for k in range(X.shape[1])])
        return inv@(z.T@z)@inv*ng/(ng-1),ng
    s,g=cov(d.spatial_block);p,h=cov(d.genus);both,_=cov(d.spatial_block.astype(str)+'|'+d.genus.astype(str))
    V=s+p-both;out={}
    for k,name in enumerate(cols):
        o={'beta':float(b[k]/sd[k])}
        for lab,v,df in [('spatial',s,g-1),('genus',p,h-1),('two_way',V,min(g,h)-1)]:
            if v[k,k]<=0:o[lab]=None;continue
            se=float(np.sqrt(v[k,k])/sd[k]);crit=float(t.ppf(.975,df))
            o[lab]={'ci95':[o['beta']-crit*se,o['beta']+crit*se],'p':float(2*t.sf(abs(o['beta']/se),df))}
        out[name]=o
    return {'status':'fit','coefficients':out,'r2_within':float(1-(e@e)/(y@y)),'clusters':[g,h]}

def analyze(z,pp,carrier,prof,alln,disp,region,tol,mincov,remove,controls,uncertain):
    z=z[z.analysis_regime.eq(region)].copy()
    support={'checklist_islands':len(z)}
    # WCVP regional species pools built from all recorded native flora, not target island outcomes alone.
    flora=alln[alln.acc.isin(prof)]
    fam=flora[['acc','wfam']].drop_duplicates()
    fam=fam[~fam.acc.duplicated(keep=False)].set_index('acc').wfam
    pool=flora.groupby('l3').acc.agg(lambda x:set(x));obs=flora.groupby('island_id').acc.agg(lambda x:set(x))
    loc=alln[['island_id','l3']].drop_duplicates();loc=loc[~loc.island_id.duplicated(keep=False)].set_index('island_id').l3
    rec=[];cov=[]
    for r in z.itertuples():
        bb=pp.get(r.sid,[]);aa=[b for b in bb if b in carrier]
        if len(aa)<5 or len(aa)/r.FinalRichNat<mincov:continue
        use=[b for b in aa if not remove or not b.startswith('bombus ')]
        if not use:continue
        sup=np.array([carrier[b] for b in use])
        l3=loc.get(r.island_id,None)
        if l3 not in pool.index:continue
        cov.append(len(aa)/r.FinalRichNat)
        for p in pool[l3]:
            if p not in fam:continue
            v,w,sym=prof[p];gap,nearest=metrics(v,w,sup,tol)
            f=int(fam[p]=='Fabaceae')
            if f and sym!=1:continue # keel-like Fabaceae is evaluated against separately coded other symmetry groups
            rec.append(dict(island_id=r.island_id,acc=p,genus=p.split()[0],fab=f,sym=sym,
                            record=int(p in obs.get(r.island_id,set())),gap=gap,nearest=nearest,
                            demand=float(w@v[:,0]),li=float(r.log_distance_to_continent_km),
                            lr=float(np.log10(1+r.FinalRichNat)),spatial_block=r.spatial_block))
    support['trait_coverage_islands']=len(cov)
    support['median_bee_fraction']=float(np.median(cov)) if cov else None
    if not rec:return support|{'status':'insufficient_support'}
    d=pd.DataFrame(rec).dropna()
    if controls=='dispersal':d['disp']=d.acc.map(disp);d=d.dropna(subset=['disp'])
    # Same island support: Fabaceae + both comparison symmetry classes.
    d['class']=np.where(d.fab.eq(1),'Fabaceae',np.where(d.sym.eq(1),'other_bilateral','other_radial'))
    for _ in range(10):
        n0=len(d)
        q=d.groupby('acc').record.agg(['size','sum'])
        eligible=q[(q['sum']>=2)&(q['size']-q['sum']>=2)].index
        d=d[d.acc.isin(eligible)]
        k=d.groupby('island_id')['class'].nunique()
        d=d[d.island_id.isin(k[k==3].index)]
        if len(d)==n0:break
    counts={k:{'species':int(v.acc.nunique()),'genera':int(v.genus.nunique()),'records':int(v.record.sum())} for k,v in d.groupby('class')}
    support.update(rows=len(d),islands=int(d.island_id.nunique()),blocks=int(d.spatial_block.nunique()),groups=counts)
    if support['islands']<50 or support['blocks']<10 or len(counts)!=3 or any(v['species']<10 or v['genera']<6 for v in counts.values()):return support|{'status':'insufficient_support'}
    d['bil']=((d.sym==1)&(d.fab==0)).astype(float)
    cols=['gap']
    for k in ('fab','bil'):
        for c in ('gap','li','lr'):
            col=k+'_'+c;d[col]=d[k]*d[c];cols.append(col)
    for c in ('li','lr'):
        col='demand_'+c;d[col]=d.demand*d[c];cols.append(col)
    if controls=='dispersal':
        for idx,k in enumerate(sorted(d.disp.unique())[1:]):
            col='disp_'+str(idx)+'_li';d[col]=d.disp.eq(k)*d.li;cols.append(col)
    # Common reference = other radial. Difference to other bilateral via exact reparameterization.
    r=fit(d,cols)
    d['fab_gap_minus_bilateral']=d.fab*d.gap
    d['rad_gap']=(d.sym==0)*d.gap
    alt=[x for x in cols if x not in ('fab_gap','bil_gap')]+['fab_gap_minus_bilateral','rad_gap']
    other=fit(d,alt)
    return support|{'fit':r,'bilateral_reference_fit':other,'status':r['status']}

def main():
    p=argparse.ArgumentParser()
    for k in ('fd','island','native','geo','wcvp','dispersal','work','output'):p.add_argument('--'+k,type=Path)
    p.add_argument('--self-test',action='store_true');a=p.parse_args()
    if a.self_test:
        v=np.array([[0.],[1.]]);w=np.array([.25,.75]);s=np.array([[0.]])
        assert metrics(v,w,s,.25)==(.75,.75)
        rng=np.random.default_rng(95);d=pd.DataFrame([(i,j) for i in range(30) for j in range(50)],columns=['acc','island_id'])
        d['genus']=d.acc//2;d['spatial_block']=d.island_id//4;d['x']=rng.normal(size=len(d));d['record']=.3*d.x+d.acc*.2+d.island_id*.4+rng.normal(0,.05,len(d))
        assert abs(fit(d,['x'])['coefficients']['x']['beta']-.3)<.02
        print('V95_SELF_TEST_PASS');return
    a.output.mkdir(parents=True,exist_ok=True)
    a.work=a.work.resolve()
    # Retrieve exact island polygons and local named native bees.
    supply=match_supply(a.island,a.geo,a.work/'marshall')
    # Separate source scope remains European-derived FD demand; no global extrapolation of interaction.
    prof=profile(a.fd)
    import pyreadr
    spec=importlib.util.spec_from_file_location('v67',Path(__file__).resolve().parents[1]/'b_legume_taxonomy_v67'/'run.py')
    v67=importlib.util.module_from_spec(spec);spec.loader.exec_module(v67)
    n=pyreadr.read_r(str(a.wcvp/'wcvp_names.rda'));mapping=v67.registry(n[next(iter(n))]);del n
    d,_=v67.reconcile(pd.read_csv(a.dispersal,low_memory=False),'Accepted_Name','Seed_Dispersal_Category',mapping,{'Hydrochory','Zoochory','Autochory','Anemochory'})
    disp=d.set_index('Accepted_Name').Seed_Dispersal_Category
    alln=pd.read_pickle(a.native);alln=alln[alln.origin_status.eq('native')].dropna(subset=['acc','wfam','l3']).drop_duplicates(['island_id','acc'])
    alln['island_id']=alln.island_id.astype(str)
    rows=[]
    for mode,(carrier,p0) in prof.items():
        keys=pd.Series(list(p0));acc=keys.map(mapping)
        df=pd.DataFrame({'raw':keys,'acc':acc}).dropna();df=df[~df.acc.duplicated(keep=False)]
        pp0={r.acc:p0[r.raw] for r in df.itertuples()}
        log('V95_PROFILE',dict(mode=mode,bee_traits=len(carrier),demand_species=len(p0),mapped_species=len(pp0)))
        for region in ('northern_midlatitude','tropical'):
            for uncertain,cov,tol,remove,ctrl in [(False,.5,.25,False,'base'),(False,.5,.25,False,'dispersal'),(True,.5,.25,False,'base'),(False,.8,.25,False,'base'),(False,.5,.5,False,'base'),(False,.5,.25,True,'base')]:
                z,pp=supply[uncertain]
                r=analyze(z,pp,carrier,pp0,alln,disp,region,tol,cov,remove,ctrl,uncertain)
                row=dict(mode=mode,region=region,uncertain=uncertain,mincov=cov,tolerance=tol,remove_Bombus=remove,controls=ctrl,**r)
                rows.append(row);log('V95_PANEL',row)
    out={'panels':rows,'source':'Marshall DOI 10.5281/zenodo.23222636, exact polygon overlap >=.9, FD pinned European visitors; no validated island service or biological absence.',
         'caveat':'Fabaceae bilateral is not proof of keel mechanics; origin is WCVP regional. FE absorb stable species/island effects, not phylogenetic slope covariance or plant-specific climatic niches. Dispersal mode interaction only; no full causal adjustment. Joint requires measured mouthparts; missing never imputed. Nominal exploratory intervals.'}
    (a.output/'V95.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
