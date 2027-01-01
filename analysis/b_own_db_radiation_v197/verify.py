"""Numerically replay aggregate fits only; all private carrier joins owner-side."""
import argparse,gzip,json,pathlib,numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
a=argparse.ArgumentParser();a.add_argument('--owner',type=pathlib.Path);opt=a.parse_args()
v=json.load(gzip.open(opt.owner,'rt')) if opt.owner else json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(p.glob('breeding*.gzpart')))))
assert v['receipt']['exclusion_open']['qualified_native_records']==1437
assert v['receipt']['pollen_deficit']['qualified_supplement_records']==1994
assert v['receipt']['autofertility']['native_species']==285
count=0
for results,moments in [('results','moments'),('sensitivity_results','sensitivity_moments')]:
    for k,m in v[moments].items():
        q=v[results][k];X=np.array(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
        for f,ys in q['coefficients'].items():
            j=m['terms'].index(f)
            for y,s in ys.items():
                i=m['outcomes'].index(y);b=B[j,i];assert np.isclose(b,s['beta'],atol=1e-8),(k,f,y)
                for scope,H in m['meat'].items():
                    G=m['clusters'][scope];se=np.sqrt(max(0,(V@H[i]@V)[j,j]*G/(G-1)));w=t.ppf(.975,G-1)*se
                    assert np.allclose(s[scope],[b-w,b+w],atol=1e-8),(k,f,y,scope)
        for i,y in enumerate(m['outcomes']):
            if '_minus_' in y:
                f,g=y.split('_minus_');assert np.allclose(B[:,i],B[:,m['outcomes'].index(f)]-B[:,m['outcomes'].index(g)],atol=1e-8)
        count+=1
assert count==(128 if opt.owner else 20)
print('PASS',count,'model fits; standardized effects, both clustered intervals, paired outcome contrasts')
