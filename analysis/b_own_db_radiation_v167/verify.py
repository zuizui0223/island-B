"""Independent anonymous pooled-moment re-fit; no private data in Actions."""
import pathlib,argparse,json,gzip
import numpy as np
from scipy.stats import t as student_t
def verify(d):
    c=d['carrier'];axes={p['axis']:p for p in c['panels']}
    assert len(axes)==5 and axes['coordinate_only']['v166_support']['islands']>=107
    a=c['strict_candidate_brackets']
    assert a['clades']>=200 and a['conditional_crown_Ma']['median']<=a['conditional_stem_Ma']['median']
    assert a['coordinate_islands']<=a['islands']
    for z in axes.values():
        assert z['immediate_sister_reference_support']['rows']<=z['reference_support']['rows']<=z['v166_support']['rows']
    seen=set();families={};fit_n=coef_n=contr_n=cluster_n=0
    for p in d['panels']:
        key=(p['axis'],p['scope'],p['kind']);assert key not in seen;seen.add(key)
        f=p['fit'];s=f['support'];m=f['result']
        assert (m['n'],m['islands'],m['genera'],m['blocks'])==(s['rows'],s['islands'],s['genera'],s['blocks'])
        assert m['endemic_species_rows']==s['endemic_species_island_rows']<=s['species_island_rows']
        if m['status']!='fit':continue
        assert s['islands']>=30 and s['blocks']>=15 and s['rows']>=200 and s['genera']>=20
        z=m['anonymous_moments'];X=z['predictors'];Y=z['responses'];M=np.asarray(z['matrix']);n=len(X);assert f['predictors']==X
        assert M.shape==(n+len(Y),n+len(Y)) and np.allclose(M,M.T)
        beta=np.linalg.solve(M[:n,:n],M[:n,n:]);B={y:dict(zip(X,beta[:,i])) for i,y in enumerate(Y)}
        for y,t in m['driver_blocks']['slopes'].items():
            for x,v in t.items():assert np.isclose(B[y][x],v,rtol=1e-8,atol=1e-8);coef_n+=1
        E=M[n:,n:]-M[n:,:n]@beta;V=np.diag(M[n:,n:]);R=1-np.diag(E)/V
        assert np.allclose(R,[m['driver_blocks']['full_r2'][y] for y in Y],atol=1e-8)
        for group,cols in f['groups'].items():
            ix=[i for i,x in enumerate(X) if x not in cols]
            br=np.linalg.solve(M[np.ix_(ix,ix)],M[np.ix_(ix,range(n,n+len(Y)))])
            er=M[n:,n:]-M[np.ix_(range(n,n+len(Y)),ix)]@br
            delta=(np.diag(er)-np.diag(E))/V
            assert np.allclose(delta,[m['driver_blocks']['unique_delta_r2'][group][y] for y in Y],atol=1e-8)
        for tag,v in [('within_genus_correlations',M[n:,n:]),('full_residual_correlations',E)]:
            c=v/np.sqrt(np.diag(v)[:,None]*np.diag(v)[None,:])
            assert np.allclose(c[0,1:],[f[tag][y] for y in Y[1:]],atol=1e-8)
        for t in m['models']:
            y=t['response'];x=t['predictor']
            if ' minus ' in y:
                u,v=y.split(' minus ');est=B[u][x]-B[v][x];contr_n+=1
            else:est=B[y][x]
            assert np.isclose(t['beta'],est,rtol=1e-8,atol=1e-8)
            if 'primary_cluster_moments' in f:
                cl=f['primary_cluster_moments'];bread=np.linalg.inv(M[:n,:n]);V=bread@np.asarray(cl['pooled_score_covariances'][y])@bread
                v=V[X.index(x),X.index(x)]
                if v>0:
                    se=np.sqrt(v);df=cl['df'];cr=student_t.ppf(.975,df)
                    assert np.isclose(t['se'],se,rtol=1e-7,atol=1e-8)
                    assert np.isclose(t['p'],2*student_t.sf(abs(est/se),df),rtol=1e-7,atol=1e-10)
                    assert np.isclose(t['lo'],est-cr*se,atol=1e-7) and np.isclose(t['hi'],est+cr*se,atol=1e-7)
                    cluster_n+=1
                else:assert 'p' not in t
            if 'p' in t:families.setdefault(p['family']+'_'+t['type'],[]).append(t)
        if 'held_contrast' in f and f['held_contrast']['supported_folds']:
            assert 1<=f['held_contrast']['supported_folds']<=5
            for g,ds in f['held_contrast']['unique_contrast_mse_gain'].items():
                for y,v in ds.items():assert 0<=v['positive_folds']<=f['held_contrast']['supported_folds']
        fit_n+=1
    assert {k:len(v) for k,v in families.items()}==d['test_families']
    for ts in families.values():
        h=0
        for j,t in enumerate(sorted(ts,key=lambda t:t['p'])):
            h=max(h,min(1,(len(ts)-j)*t['p']));assert np.isclose(h,t['p_holm_family'])
    mp={(p['axis'],p['scope'],p['kind']):p['fit']['support'] for p in d['panels']}
    for axis in axes:
        assert mp[(axis,'joint_age','dated')]==mp[(axis,'joint_age','accumulation')]
        assert mp[(axis,'joint_age','dated')]==mp[(axis,'joint_phase','dated')]==mp[(axis,'joint_phase','accumulation')]
    print('PASS',len(seen),'panels;',fit_n,'anonymous moment refits;',coef_n,'slopes;',contr_n,'direct paired contrasts;',cluster_n,'cluster-SE/p checks;',sum(d['test_families'].values()),'Holm tests.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);a=p.parse_args();q=pathlib.Path(a.results)
    verify(json.loads(gzip.decompress(q.read_bytes()) if q.suffix=='.gz' else q.read_bytes()))
