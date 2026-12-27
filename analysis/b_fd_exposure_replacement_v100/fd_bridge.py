"""Replay fd PR179 exact loss decomposition; derive pre-shock replacement separately."""
import argparse, hashlib, json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd

SCRIPT_BLOB = '9b3db9ce03adde63ae5463deb7604d2394b81cf9'
MODES = ('all','noBombus','no4')
METRICS = ['exposure','replacement','replacement5','cross_genus','degree','singleton',
           'total','local_reference','identity','mean_size']
def replacement(values, genera, threshold=.25):
    x=np.asarray(values,float); g=np.asarray(genera)
    near=np.abs(x[:,None]-x[None,:])<=threshold
    np.fill_diagonal(near,False)
    return float(near.any(1).mean()),float((near&(g[:,None]!=g[None,:])).any(1).mean())

def aggregate(rows, exclude=None):
    d=rows if exclude is None else rows[rows.source.ne(exclude)]
    # All modes use identical plant/web roster; source groups weighted equally.
    a=d.groupby(['plant','mode','source'])[METRICS].mean().groupby(['plant','mode']).mean()
    counts=d.groupby(['plant','mode']).agg(webs=('web','nunique'),sources=('source','nunique'),
                                          family=('family','first'),symmetry=('sym','first'))
    return counts.join(a).reset_index()

def covariance(plants, pt, par, dep):
    root=set(par.values())-set(par)
    assert len(root)==1
    root=next(iter(root)); internal=set(par.values())
    names=[p for p in plants if p in pt and pt[p] in par and pt[p] not in internal]
    paths=[]
    for p in names:
        i=pt[p]; path={}
        while i in par:
            assert i not in path
            path[i]=float(dep[i]); i=par[i]
        assert i==root and all(np.isfinite(v) and v>=0 for v in path.values())
        paths.append(path)
    depths=np.array([sum(p.values()) for p in paths])
    assert len(names)>0 and (depths>0).all()
    c=np.array([[sum(a[i] for i in a.keys()&b.keys()) for b in paths] for a in paths])
    c=c/np.sqrt(depths[:,None]*depths[None,:])
    assert np.allclose(c,c.T) and np.allclose(np.diag(c),1) and np.linalg.eigvalsh(c).min()>-1e-7
    return pd.DataFrame(c,index=names,columns=names)

def replay(fd, dest, audit):
    fd=fd.resolve();dest=dest.resolve();audit=audit.resolve()
    dest.mkdir(parents=True,exist_ok=True);audit.mkdir(parents=True,exist_ok=True)
    from source_retry import install
    install(os.environ.get('FD_EUPPOLLNET_DIR'),audit/'FD_FETCH_AUDIT.json')
    os.chdir(fd);sys.path.insert(0,str(fd/'scripts'))
    path=Path('scripts/all_family_loss.py');data=path.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==SCRIPT_BLOB
    source=data.decode(); marker="        if f!=.5:continue\n"
    assert source.count(marker)==1
    # Capture the original exact 50% paired table and preserve RNG/order/metrics.
    source=source.replace(marker, marker+"        capture[mode]=v.copy()\n")
    ns={'__name__':'__main__','__file__':str(path),'capture':{}}
    exec(compile(source,str(path),'exec'),ns)
    result=ns['out']; rows=[]
    expected={'all':(.31631,.30465,.01165),'noBombus':(.25547,.25917,-.00370),'no4':(.23940,.23130,.00809)}
    assert len(ns['fixed'])==496
    for mode in MODES:
        v=ns['capture'][mode]
        assert len(v)==1669 and v.family.nunique()==55 and v.plant.nunique()==312
        assert v.conservative.sum()==1542
        got=result['modes'][mode]['effects']['0.5']['conservative']['paired_symmetry']['mean']
        assert np.allclose([got['extra_uncovered'],got['extra_exposure'],got['extra_local']],expected[mode],atol=0.00002,rtol=0),got
        exclusions=set() if mode=='all' else {'bombus'} if mode=='noBombus' else ns['removed']
        # No realized removal identity is used to define replacement.
        rosters={(wi,p):[i for i in a if ns['names'][ns['bs'][i]].split()[0] not in exclusions]
                 for wi,(key,pl) in enumerate(sorted(ns['fixed'].items())) for p,a in pl.items()}
        for r in v[v.conservative].itertuples():
            a=np.array(rosters[r.web,r.plant],int); assert len(a)>0
            y=ns['y'][a];g=ns['bg'][a]
            red, cross=replacement(y,g);red5,_=replacement(y,g,.5)
            assert abs(r.extra_uncovered-r.extra_exposure-r.extra_local)<1e-10
            rows.append(dict(plant=r.plant,web=r.web,source=r.source,family=r.family,sym=r.sym,mode=mode,
                exposure=r.extra_lost,replacement=red,replacement5=red5,cross_genus=cross,
                degree=len(a),singleton=float(len(a)==1),total=r.extra_uncovered,
                local_reference=r.extra_exposure,identity=r.extra_local,mean_size=float(y.mean())))
    rows=pd.DataFrame(rows)
    common=rows[rows['mode'].eq('no4') & rows.degree.ge(2)][['plant','web']]
    assert not common.duplicated().any()
    keys=[set(zip(rows.loc[rows['mode'].eq(m),'plant'],rows.loc[rows['mode'].eq(m),'web'])) for m in MODES]
    assert keys[0]==keys[1]==keys[2]
    info={'pinned_fd_sha':'919ce4aaea26d0e43d3e09b9fabef1bbb1e23487','source_blob':SCRIPT_BLOB,
          'source_results':{m:result['modes'][m]['effects']['0.5']['conservative']['paired_symmetry'] for m in MODES},
          'panels':{}}
    cov=covariance(sorted(rows.plant.unique()),ns['pt'],ns['par'],ns['dep'])
    cov.to_csv(dest/'FD_PLANT_COV.csv')
    for name,part in [('fixed',rows),('degree2_fixed',rows.merge(common,on=['plant','web'],validate='many_to_one'))]:
        folder=dest/name;folder.mkdir(exist_ok=True)
        tab=aggregate(part)
        tab.to_csv(folder/'species.csv',index=False)
        # Local-only intermediates, not artifacts. Preserve source omission uncertainty.
        omitted=[]
        for ix,source in enumerate(sorted(part.source.unique())):
            a=aggregate(part,source);a['omit']=ix;omitted.append(a)
        pd.concat(omitted,ignore_index=True).to_csv(folder/'source_loo.csv',index=False)
        info['panels'][name]={'rows_per_mode':part.groupby('mode').size().to_dict(),
          'species':int(tab.plant.nunique()),'families':int(tab.family.nunique()),
          'admitted_per_mode':tab[tab.webs.ge(3)&tab.sources.ge(2)].groupby('mode').size().to_dict(),
          'tree_species':int(tab.plant.isin(cov.index).groupby(tab['mode']).sum().iloc[0])}
    (audit/'FD_AUDIT.json').write_text(json.dumps(info,indent=2,allow_nan=False))
    print('FD_AUDIT',json.dumps(info,allow_nan=False),flush=True)

def self_test():
    assert replacement([0,.2,1],[0,1,1])== (2/3,2/3)
    assert replacement([0],[0])==(0,0)
    assert replacement([0,.1],[0,0])==(1,0)
    c=covariance(['a','b'],{'a':1,'b':2},{1:3,2:3,3:4},{1:1,2:1,3:1})
    assert np.allclose(c,[[1,.5],[.5,1]])
    print('FD_BRIDGE_TEST_PASS')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true')
    for k in ['fd','dest','audit']:p.add_argument('--'+k,type=Path)
    a=p.parse_args()
    if a.self_test:self_test()
    else:replay(a.fd,a.dest,a.audit)
