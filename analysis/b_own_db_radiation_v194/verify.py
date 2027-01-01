"""Verify fixed carrier counts, full declared primary model normal equations,
clustered intervals, paired outcome and predictor contrasts from pooled moments.
Does not execute private biological joins and is not independent replication."""
import gzip,json,pathlib,numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
a=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(p.glob('compact*.gzpart')))))
r=a['result']
assert (r['native_species'],r['native_islands'],r['native_rows'],r['links'],r['observed_islands'])==(51881,425,150531,16581,123)
def replay(results,moments,pair=False):
    for k,M in moments.items():
        q=results[k];assert q['status']=='fit'
        X=np.array(M['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,M['xy']);terms=M['terms']
        for f,z in q['coefficients'].items():
            j=terms.index(f)
            for i,y in enumerate(M['outcomes'] if not pair else ['one']):
                s=z[y] if not pair else z;b=B[j,i] if not pair else B[j]
                assert np.isclose(b,s['beta'],atol=1e-8)
                for c,H in M['meat'].items():
                    G=M['clusters'][c];A=np.array(H if pair else H[i]);se=np.sqrt(max(0,(V@A@V)[j,j]*G/(G-1)));w=t.ppf(.975,G-1)*se
                    assert np.allclose(s[c],[b-w,b+w],atol=1e-8)
        if not pair:
            for i,y in enumerate(M['outcomes']):
                if '_minus_' in y:
                    f,g=y.split('_minus_');assert np.allclose(B[:,i],B[:,M['outcomes'].index(f)]-B[:,M['outcomes'].index(g)],atol=1e-8)
    print('Replayed',len(moments),'of',sum(z['status']=='fit' for z in results.values()))
replay(r['macro'],a['macro_moments'])
replay(r['pairs'],a['pair_moments'],True)
replay(a['bridge_result'],a['bridge_moments'])
for k,M in a['bridge_moments'].items():
    X=np.array(M['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,M['xy']);terms=M['terms']
    for f,g in [('pool_fd','projected_portfolio_FD'),('local_backup','projected_backup')]:
        n=k+'/'+f+'_minus_'+g
        if n not in a['bridge_contrasts']:continue
        z=np.eye(len(terms))[terms.index(f)]-np.eye(len(terms))[terms.index(g)]
        for i,y in enumerate(M['outcomes']):
            s=a['bridge_contrasts'][n][y];b=z@B[:,i];assert np.isclose(b,s['beta'],atol=1e-8)
            for c,H in M['meat'].items():
                G=M['clusters'][c];se=np.sqrt(max(0,z@V@H[i]@V@z*G/(G-1)));w=t.ppf(.975,G-1)*se
                assert np.allclose(s[c],[b-w,b+w],atol=1e-8)
for k,q in r['pairs'].items():
    if k.endswith('/hellinger_excess') and q['status']=='fit':
        d=r['pairs'][k.replace('/hellinger_excess','/hellinger')];s=r['pairs'][k.replace('/hellinger_excess','/hellinger_same')]
        for f,x in q['coefficients'].items():assert np.isclose(x['beta'],d['coefficients'][f]['beta']-s['coefficients'][f]['beta'],atol=1e-8)
print('PASS same-carrier and predeclared model family replay')
