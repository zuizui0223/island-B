"""Replay privacy-preserving weighted fit moments; not a rerun of private joins."""
import gzip,json,pathlib,numpy as np
from scipy.stats import t
d=json.load(gzip.open(pathlib.Path(__file__).parent/'results/pairs.json.gz','rt'))
assert d['source']['old_edges']==16581
assert d['source']['total_edges']>=16581
assert d['support']['strict']['pairs']==19585
assert d['traits']['symmetry_species']>0
assert d['support']['strict/rare3']['pairs']<=d['support']['strict/rare2']['pairs']
assert d['support']['anchor_3']['pairs']<=d['support']['genus_3']['pairs']
for k,m in d['moments'].items():
    q=d['results'][k]
    X=np.array(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
    assert q['status']=='fit'
    for f,s in q['coefficients'].items():
        j=m['terms'].index(f);b=B[j];assert np.isclose(b,s['beta'],atol=1e-8),(k,f)
        for c,H in m['meat'].items():
            G=m['clusters'][c];w=t.ppf(.975,G-1)*np.sqrt(max(0,(V@H@V)[j,j]*G/(G-1)))
            assert np.allclose(s[c],[b-w,b+w],atol=1e-8),(k,f,c)
assert sum(x['status']=='fit' for x in d['results'].values())==len(d['moments'])
print('PASS',len(d['moments']),'weighted model moment replays and clustered confidence intervals; strict roster preserved')
