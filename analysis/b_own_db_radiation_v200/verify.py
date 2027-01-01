"""Replay aggregate model coefficients and cluster intervals, without private rows."""
import gzip,json,pathlib,numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
total=0
for filename in ['visitor','flower','extra','scale','canary']:
    d=json.load(gzip.open(p/(filename+'_results.json.gz'),'rt'))
    if filename=='visitor':
        s=d['support']['primary/combined/tongue']
        assert s['m2']['pairs']==235 and s['m3']['pairs']==127
        assert s['strict_m2']['pairs']==7 and s['strict_m3']['pairs']==5
        assert d['receipt']['primary/combined/tongue']['measured_species']==448
        assert d['support']['bee_union/combined/tongue']['m2']['pairs']==262
    elif filename=='flower':
        assert d['receipt']['nhm_tube']['native_species']==2472
        assert d['support']['canary_max_flower_length/strict']['pairs']==446
        assert d['support']['nhm_tube/strict']['tongue_m2']==0
    elif filename=='extra':
        assert d['receipt']['novel_native_edges']==54 and d['receipt']['strict_joint_pairs']==0
    elif filename=='scale':
        assert d['receipt']['local_joint_profiles']==668
    elif filename=='canary':
        assert d['receipt']['no_global_inference'] and d['support']['flower_vs_leaf']['pairs']==446
    assert sum(q['status']=='fit' for q in d['results'].values())==len(d['moments'])
    for k,m in d['moments'].items():
        q=d['results'][k];X=np.array(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
        for f,s in q['coefficients'].items():
            j=m['terms'].index(f);b=B[j];assert np.isclose(b,s['beta'],atol=1e-8),(filename,k,f)
            for c,H in m['meat'].items():
                G=m['clusters'][c];w=t.ppf(.975,G-1)*np.sqrt(max(0,(V@H@V)[j,j]*G/(G-1)))
                assert np.allclose(s[c],[b-w,b+w],atol=1e-8),(filename,k,f,c)
    total+=len(d['moments']);print(filename,'PASS',len(d['moments']),'fits')
print('PASS',total,'replayed fits; private join not rerun')
