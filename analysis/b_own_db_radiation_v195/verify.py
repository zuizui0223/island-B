"""Aggregate numerical replay only. Private biological joins run owner-side."""
import gzip,json,pathlib,numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
a=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(p.glob('morph*.gzpart')))))
r=json.loads((p/'radiation_summary.json').read_text())
assert a['receipt']['network']['all_edges']==16581
assert a['receipt']['sources']['combined']['named_species']==2653
assert a['coverage']['combined/itd']['measured_network_visitors']==450
assert r['published']==r['count_valid']
assert r['published']['rows']==234 and r['published']['radiations']==34
assert r['geography']['matched']==30 and r['direct_at_least_two']['rows']==13
assert len(a['moments'])==sum(z['status']=='fit' for z in a['results'].values())
for k,m in a['moments'].items():
    q=a['results'][k];X=np.array(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
    for f,ys in q['coefficients'].items():
        j=m['terms'].index(f)
        for y,s in ys.items():
            i=m['outcomes'].index(y);b=B[j,i];assert np.isclose(b,s['beta'],atol=1e-8)
            for scope,H in m['meat'].items():
                G=m['clusters'][scope];se=np.sqrt(max(0,(V@H[i]@V)[j,j]*G/(G-1)));w=t.ppf(.975,G-1)*se
                assert np.allclose(s[scope],[b-w,b+w],atol=1e-8)
    for i,y in enumerate(m['outcomes']):
        if '_minus_' in y:
            f,g=y.split('_minus_');assert np.allclose(B[:,i],B[:,m['outcomes'].index(f)]-B[:,m['outcomes'].index(g)],atol=1e-8)
print('PASS',len(a['moments']),'pooled model fits;',len(a['results']),'attempts; independent radiation join audit')
