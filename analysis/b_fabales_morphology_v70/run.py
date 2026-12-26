import argparse, hashlib, json, re, sys
from collections import Counter
from pathlib import Path
import numpy as np, pandas as pd, openpyxl
import importlib.util
spec=importlib.util.spec_from_file_location('v69',Path(__file__).resolve().parents[1]/'b_fabaceae_continuity_v69'/'run.py')
v69=importlib.util.module_from_spec(spec);spec.loader.exec_module(v69)
regression, PCS=v69.regression,v69.PCS
SHA='3a047fe77465c50d86f3b484add9e8ebb6d3523c2ba5521e1040780e5c112be3'
N=199
AXES=[3,5,8,9]
CODES=[{'keeled':1,'non-keeled':0},{'bilateral':1,'radial':0},{'yes':1,'no':0},{'yes':1,'no':0}]
MET=['keel','rao','disconnected','profiles']
def parse(p):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
    rows=openpyxl.load_workbook(p,read_only=True,data_only=True).active.values
    head=next(rows)
    assert [str(head[i]).strip().lower() for i in AXES]==['flower type','corolla symmetry','enclosed reproductive organs','3 distinct petal/sepal (i.e., petaloid sepals) types']
    data={}; sub=None; audit=[Counter() for _ in AXES]; conflict=set()
    for r in rows:
        g=str(r[0] or '').strip()
        if g.startswith('Sources used'):break
        h=re.fullmatch(r'4[a-f]-\s*Subfamily\s+(\w+)',g,re.I)
        if h:sub=h.group(1);continue
        if not sub or not re.fullmatch('[A-Z][a-zA-Z-]+',g) or r[1] is None:continue
        vals=[str(r[i] or '').strip().casefold() for i in AXES]
        for a,v in zip(audit,vals):a[v]+=1
        v=tuple(c.get(x,-1) for c,x in zip(CODES,vals))
        key=g.casefold(); entry=(sub,v)
        if key in data and data[key]!=entry:conflict.add(key)
        data[key]=entry
    for g in conflict:data.pop(g,None)
    assert len(data)>500 and len({v[0] for v in data.values()})==6
    return data,[dict(a) for a in audit],len(conflict)
def metrics(x):
    # x is one equal-weight row per genus, complete binary profiles only.
    n=len(x); u,c=np.unique(x,axis=0,return_counts=True); k=len(u)
    D=np.abs(u[:,None]-u).sum(axis=2)
    w=c/n; rao=float(w@D@w/4)
    remaining=set(range(k)); largest=0
    while remaining:
        seen={remaining.pop()}; stack=list(seen)
        while stack:
            z=stack.pop()
            q={int(j) for j in np.flatnonzero(D[z]<=1)} & remaining
            remaining-=q;seen|=q;stack.extend(q)
        largest=max(largest,len(seen))
    return np.array([x[:,0].mean(),rao,1-largest/k,k])
def panel(d,g,src,rng):
    d=d.copy(); d['genus']=d.acc.str.split().str[0].str.casefold()
    base=d[['island_id','genus']].drop_duplicates()
    g=g.join(base.groupby('island_id').size().rename('n_genus'))
    matches={x:v for x,v in src.items() if x in set(base.genus)}
    complete={x:v for x,v in matches.items() if min(v[1])>=0}
    arrays={s:np.array([v[1] for v in complete.values() if v[0]==s]) for s in sorted({v[0] for v in complete.values()})}
    arrays['all']=np.array([v[1] for v in complete.values()])
    data=base[base.genus.isin(complete)]
    cache={}; rec=[]
    for i,z in data.groupby('island_id'):
        if len(z)<5:continue
        x=np.array([complete[a][1] for a in z.genus]); ob=metrics(x)
        r=dict(zip(MET,ob));r['island_id']=i;r['n']=len(x)
        counts=tuple(sorted(Counter(complete[a][0] for a in z.genus).items()))
        for kind,sig in [('count',(('all',len(x)),)),('subfamily',counts)]:
            if sig not in cache:
                draws=np.array([metrics(np.concatenate([arrays[s][rng.choice(len(arrays[s]),n,replace=False)] for s,n in sig])) for _ in range(N)])
                cache[sig]=draws
            ds=cache[sig]
            for j,m in enumerate(MET):
                r[kind+'_'+m]=float(ob[j]-ds[:,j].mean()) if ds[:,j].std()>1e-10 else np.nan
            # conditional on number of occupied profiles for connectivity only
            same=ds[ds[:,3]==ob[3],2]
            r[kind+'_profile_matched_disconnected']=float(ob[2]-same.mean()) if len(same)>=30 and same.std()>1e-10 else np.nan
        rec.append(r)
    cov={'regional_genera':int(base.genus.nunique()),'matched':len(matches),'complete':len(complete),'eligible_islands':len(rec),'profiles':len(set(v[1] for v in complete.values()))}
    if not rec:return {'coverage':cov,'models':{}}
    z=pd.DataFrame(rec).set_index('island_id').join(g)
    z['coverage']=z.n/z.n_genus
    # explicit extra genus-richness covariate by residualizing via extended regression PCS list.
    z['log_genus']=np.log10(z.n_genus)
    if 'log_genus' not in PCS:PCS.append('log_genus')
    cov.update({'blocks':int(z.spatial_block.nunique()),'median_coverage':float(z.coverage.median())})
    models={m:regression(z,m,20,len(complete),'regional genus morphology association') for m in rec[0] if m not in ['island_id','n']}
    return {'coverage':cov,'models':models}
def main():
    p=argparse.ArgumentParser()
    for k in ['workbook','native','islands','geography','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();src,audit,conflict=parse(a.workbook)
    o=pd.read_pickle(a.native);native=o[o.origin_status.eq('native')].dropna(subset=['acc','wfam']); leg=native[native.wfam.eq('Fabaceae')]
    I=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
    G=pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id')
    g=I.join(G).dropna().join(native.groupby('island_id').acc.nunique().rename('n_all')).join(leg.groupby('island_id').acc.nunique().rename('n_legume'))
    g=g[g.area_km2.gt(0)&g.distance_to_continent_km.ge(0)&g.n_all.ge(50)&g.n_legume.ge(5)].copy()
    for y,x in [('li',g.distance_to_continent_km+1),('la',g.area_km2),('ln_all',g.n_all),('ln_legume',g.n_legume)]:g[y]=np.log10(x)
    rng=np.random.default_rng(261226)
    out={'source_sha256':SHA,'source_genera':len(src),'source_complete':sum(min(v[1])>=0 for v in src.values()),'conflicting_genera':conflict,'raw_state_audit':audit,'panels':{}}
    for r,z in g.groupby('analysis_regime'):
        out['panels'][r]=panel(leg[leg.island_id.isin(z.index)][['island_id','acc']].drop_duplicates(),z,src,rng)
    from statsmodels.stats.multitest import multipletests
    fits=[m for z in out['panels'].values() for m in z['models'].values() if 'p' in m]
    if fits:
        for m,q in zip(fits,multipletests([m['p'] for m in fits],method='fdr_bh')[1]):m['q']=float(q)
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('B70_RESULT',json.dumps({k:v for k,v in out.items() if k!='raw_state_audit'},allow_nan=False),flush=True)
def fixture():
    x=np.array([[0,0,0,0],[1,0,0,0],[1,1,1,1]])
    assert np.isclose(metrics(x)[2],1/3) and metrics(x[:2])[2]==0
    assert np.isclose(metrics(x)[1],np.abs(x[:,None]-x).mean())
    assert metrics(np.zeros((5,4),int))[2]==0
    print('B70 geometry fixtures passed')
if __name__=='__main__':
    fixture()
    if '--self-test' not in sys.argv:main()
