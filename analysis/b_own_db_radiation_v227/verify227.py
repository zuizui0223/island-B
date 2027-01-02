from pathlib import Path
import json,gzip,base64,hashlib
import numpy as np
from scipy.stats import t
R=Path(__file__).resolve().parent/'results'
def main():
 r=json.loads((R/'receipt.json').read_text());raw=b''.join(base64.b64decode(x.read_bytes()) for x in sorted(R.glob('replay.part*')))
 assert hashlib.sha256(raw).hexdigest()==r['replay_sha256'];v=json.loads(gzip.decompress(raw));n=0
 for k,m in v['moments'].items():
  xx=np.array(m['xx']);xy=np.array(m['xy']);iv=np.linalg.inv(xx);b=np.linalg.solve(xx,xy);c=v['models'][k]['coef']
  for i,a in enumerate(m['terms']):
   for j,y in enumerate(m['outcomes']):
    o=c[a][y];assert np.isclose(o['beta'],b[i,j],rtol=1e-7,atol=1e-8),(k,a,y)
    for cl in m['clusters']:
     G=m['clusters'][cl];M=np.array(m['meat'][cl][j]);q=t.ppf(.975,G-1)*np.sqrt(max(0,(iv@M@iv)[i,i]*G/(G-1)))
     assert np.allclose(o[cl],[b[i,j]-q,b[i,j]+q],rtol=1e-6,atol=1e-7),(k,a,y,cl)
    if y.startswith('delta_'):
     for u in m['outcomes']:
      if y.startswith('delta_'+u+'_') and y[len('delta_'+u+'_'):] in m['outcomes']:
       w=y[len('delta_'+u+'_'):];assert np.isclose(b[i,j],b[i,m['outcomes'].index(u)]-b[i,m['outcomes'].index(w)])
  n+=1
 assert n==len(r['replay_models'])
 for tag,records in v['descriptive_moments'].items():
  for y,q in records.items():
   N=q['n'];mean=q['sum']/N;assert np.isclose(mean,q['target']['mean']);assert q['positive']==q['target']['positive']
   if N>1:
    sd=np.sqrt(max(0,(q['sum2']-q['sum']**2/N)/(N-1)));h=t.ppf(.975,N-1)*sd/np.sqrt(N)
    assert np.allclose([mean-h,mean+h],q['target']['ci'])
 print('Verified descriptive panels',len(v['descriptive_moments']))

 Path('b_v227_verified.json').write_text(json.dumps({'verified':n,'all_fitted':v['fits'],'receipt':v['receipt']},indent=2))
 print('Verified',n,'model coefficient and interval panels.')
if __name__=='__main__':main()
