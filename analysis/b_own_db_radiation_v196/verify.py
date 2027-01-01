"""Replay all available aggregate normal equations; owner data remain private."""
import argparse,gzip,json,pathlib,numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
a=argparse.ArgumentParser();a.add_argument('--owner',type=pathlib.Path);opt=a.parse_args()
v=json.load(gzip.open(opt.owner,'rt')) if opt.owner else json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(p.glob('partition*.gzpart')))))
assert v['receipt']['all_edges']==16581 and v['receipt']['partition_islands']==55
count=0
for results,moments in [('results','moments'),('sensitivity_results','sensitivity_moments')]:
    for k,m in v[moments].items():
        q=v[results][k];X=np.array(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
        for f,ys in q['coefficients'].items():
            j=m['terms'].index(f)
            for y,s in ys.items():
                i=m['outcomes'].index(y);b=B[j,i];assert np.isclose(b,s['beta'],atol=1e-8)
                for scope,H in m['meat'].items():
                    G=m['clusters'][scope];se=np.sqrt(max(0,(V@H[i]@V)[j,j]*G/(G-1)));w=t.ppf(.975,G-1)*se
                    assert np.allclose(s[scope],[b-w,b+w],atol=1e-8),(k,f,y,scope)
        for i,y in enumerate(m['outcomes']):
            if '_minus_' in y:
                f,g=y.split('_minus_');assert np.allclose(B[:,i],B[:,m['outcomes'].index(f)]-B[:,m['outcomes'].index(g)],atol=1e-8)
        count+=1
for k,s in v['marginal'].items():
    panel,level,z,y=k.split('/');key=panel+'/'+level+'/opportunity_x_backup'
    m=v['moments'][key];V=np.linalg.inv(m['xx']);B=np.linalg.solve(m['xx'],m['xy']);i=m['outcomes'].index(y);w=np.zeros(len(m['terms']));w[m['terms'].index('pool_fd')]=1;w[m['terms'].index('pool_fd:local_backup')]=float(z);b=w@B[:,i]
    assert np.isclose(b,s['beta'],atol=1e-8)
    for scope,H in m['meat'].items():
        G=m['clusters'][scope];se=np.sqrt(max(0,w@V@H[i]@V@w*G/(G-1)));r=t.ppf(.975,G-1)*se;assert np.allclose(s[scope],[b-r,b+r],atol=1e-8)
assert count==(44 if opt.owner else 20)
print('PASS',count,'aggregate model fits; all reported coefficients, cluster intervals, contrasts and marginal slopes checked')
