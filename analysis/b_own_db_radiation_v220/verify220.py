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
     _,a1,a2=y.split('_',2)
     # named endpoint can include underscores; check explicit available splits.
     for u in m['outcomes']:
      if y.startswith('delta_'+u+'_') and y[len('delta_'+u+'_'):] in m['outcomes']:
       w=y[len('delta_'+u+'_'):];assert np.isclose(b[i,j],b[i,m['outcomes'].index(u)]-b[i,m['outcomes'].index(w)])
  n+=1
 assert n==len(r['replay_models'])
 Path('b_v220_verified.json').write_text(json.dumps({'models':n,'attempted':v['attempted'],'fitted_owner':v['fitted'],'receipt':v['receipt']},indent=2))
 print('Verified',n,'joint model coefficient and interval panels')
if __name__=='__main__':main()
