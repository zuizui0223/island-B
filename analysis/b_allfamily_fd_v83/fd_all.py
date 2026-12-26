"""Recompute three morphology panels from pinned FD sources; no raw links exported."""
import sys,os,json
from pathlib import Path
import numpy as np,pandas as pd
fd=Path(sys.argv[1]).resolve();dest=Path(sys.argv[2]).resolve();dest.mkdir(parents=True,exist_ok=True)
os.chdir(fd);sys.path.insert(0,str(fd/'scripts'))
source=Path('scripts/fabaceae_force_targeted_bridge.py').read_text()
marker='# Whole keel/wing estimates from PROTA'
assert source.count(marker)==1
n={'__name__':'__main__','__file__':'scripts/fabaceae_force_targeted_bridge.py'}
exec(compile(source.split(marker)[0],'scripts/fabaceae_force_targeted_bridge.py','exec'),n)
ns=n['n']['ns'];mouth=n['newmouth']
names,bs,sites,sy,family,mp,T=[ns[k] for k in ['names','bs','sites','sy','plant_family','mp','T']]
gen=lambda s:s.split()[0]
excluded={'bombus','lasioglossum','apis','megachile'}
eligible=set(bs)
fab={p for p in set().union(*(set(v) for v in sites.values())) if family.get(p)=='fabaceae' and sy.get(p)==1}
fixed=[]
for key,pl in sorted(sites.items()):
    if len(pl)<5 or len(set().union(*pl.values()))<5:continue
    q={p:sorted(set(a)&eligible) for p,a in pl.items() if any(gen(names[i]) not in excluded for i in set(a)&eligible)}
    if q:fixed.append((key,q))
print('BASE_SUPPORT',len(fixed),sum(len(set(q)&fab) for _,q in fixed),flush=True)
# Original v79 fixed roster must agree in counts; no silently changed plant set definition.
assert sum(bool(set(q)&fab) for _,q in fixed)==297 and sum(len(set(q)&fab) for _,q in fixed)==528
measured={i for i in bs if names[i] in mouth}
assert len(measured)>=133
panels={}
for panel in ['size_all','size_measured','joint_measured']:
    ix=list(bs) if panel=='size_all' else sorted(measured)
    im={i:j for j,i in enumerate(ix)}
    x=np.array([[T[i]] if panel!='joint_measured' else [T[i],np.log2(mouth[names[i]])] for i in ix])
    Z=ns['surrogates'](ix,x)
    gg=np.array([gen(names[i]) for i in ix]);rr=[]
    for wi,(key,pl) in enumerate(fixed):
        pool=set().union(*(set(a) for a in pl.values()))
        no4={i for i in pool if gen(names[i]) not in excluded}
        if panel!='size_all' and (len(pool&measured)<.5*len(pool) or len(no4&measured)<max(2,.5*len(no4))):continue
        pool0=np.array(sorted(im[i] for i in pool if i in im))
        for p in sorted(pl):
            a=set(pl[p]);b={i for i in a if gen(names[i]) not in excluded}
            if panel!='size_all' and (len(a&measured)<.5*len(a) or len(b&measured)<max(1,.5*len(b))):continue
            aa=np.array(sorted(im[i] for i in a if i in im))
            rr.append((wi,key,p,pool0,aa))
    out=[];nulls=[]
    for mode in ['all','noBombus','no4']:
        exc=set() if mode=='all' else {'bombus'} if mode=='noBombus' else excluded
        rows=[];A=[]
        for wi,key,p,pool0,aa in rr:
            a=aa[~np.isin(gg[aa],list(exc))];pool=pool0[~np.isin(gg[pool0],list(exc))]
            assert len(a)>0 and np.all(np.isin(a,pool))
            cols,v=ns['metrics'](Z,a,pool,gg,.25);_,w=ns['metrics'](Z,a,pool,gg,.5)
            d=dict(zip(cols,v[0]));e=dict(zip(cols,w[0]))
            rows.append(dict(plant=p,source=mp[key[0]],web=wi,nbee=len(a),red=d['cross_genus_redundant'],red5=e['cross_genus_redundant'],anyred=d['redundant'],extra_uncovered=d['extra_uncovered_50'],large_exposure=d['exposure_50']))
            A.append(v[:,cols.index('cross_genus_redundant')])
        tab=pd.DataFrame(rows);A=np.array(A)
        for p,h in tab.groupby('plant'):
            cc=['red','red5','anyred','extra_uncovered','large_exposure','nbee']
            v=h.groupby(['source','web'])[cc].mean().groupby('source').mean().mean()
            weight=(1/h.groupby('source').web.transform('nunique')/h.source.nunique()).to_numpy()
            z=weight@A[h.index];assert abs(z[0]-v.red)<1e-9
            out.append(dict(plant=p,mode=mode,webs=h.web.nunique(),sources=h.source.nunique(),symmetry=sy.get(p,np.nan),**v.to_dict()))
            nulls.append(dict(plant=p,mode=mode,**{f'n{i}':val for i,val in enumerate(z[1:])}))
    d=dest/panel;d.mkdir(exist_ok=True)
    pd.DataFrame(out).to_csv(d/'FD_SPECIES.csv',index=False);pd.DataFrame(nulls).to_csv(d/'FD_NULL.csv',index=False)
    panels[panel]={'webs':len({r[0] for r in rr}),'rows':len(rr),'plants':len({r[2] for r in rr}),'bee_species':len(ix),'row_keys':[(r[0],r[2]) for r in rr]}
    print('FD_PANEL',panel,{k:v for k,v in panels[panel].items() if k!='row_keys'},flush=True)
assert panels['size_measured']['row_keys']==panels['joint_measured']['row_keys']
(dest/'FD_SUPPORT.json').write_text(json.dumps({k:{a:b for a,b in v.items() if a!='row_keys'} for k,v in panels.items()},indent=2))

# Original FD V.PhyloMaker2 tip roster, exact names only. Root-shared Brownian covariance.
support=pd.read_csv(dest/'size_all'/'FD_SPECIES.csv')
candidates=sorted(set(support.loc[support['mode'].eq('all')&support.webs.ge(3)&support.sources.ge(2),'plant'])&set(ns['pt']))
par=ns['par'];dep=ns['dep']
# Index by actual edges, not by 1..number-of-edges: original source can have sparse IDs.
roots=set(par.values())-set(par);assert len(roots)==1,roots
root=next(iter(roots));internal=set(par.values())
plants=[p for p in candidates if ns['pt'][p] in par and ns['pt'][p] not in internal]
assert len(plants)>30
paths=[]
for p in plants:
    i=ns['pt'][p];path={};seen=set()
    while i in par:
        assert i not in seen;seen.add(i);path[i]=float(dep[i]);i=par[i]
    assert i==root and all(np.isfinite(v) and v>=0 for v in path.values())
    paths.append(path)
depth=np.array([sum(p.values()) for p in paths]);assert (depth>0).all()
C=np.array([[sum(a[i] for i in a.keys()&b.keys()) for b in paths] for a in paths])
C=C/np.sqrt(depth[:,None]*depth[None,:])
assert np.allclose(C,C.T) and np.allclose(np.diag(C),1) and np.linalg.eigvalsh(C).min()>-1e-7
print('PLANT_TREE_MATCH_QC',len(candidates),len(plants),'missing_edges_or_internal_ids',len(candidates)-len(plants),flush=True)
pd.DataFrame(C,index=plants,columns=plants).to_csv(dest/'FD_PLANT_COV.csv')
print('PLANT_PHYLOGENY_EXACT',len(plants),flush=True)
# Same prospective eligibility as completed v82 audit, without relaxing the gate.
for panel,expected in [('size_all',170),('size_measured',131),('joint_measured',131)]:
    h=pd.read_csv(dest/panel/'FD_SPECIES.csv')
    assert int((h['mode'].eq('all')&h.webs.ge(3)&h.sources.ge(2)).sum())==expected
