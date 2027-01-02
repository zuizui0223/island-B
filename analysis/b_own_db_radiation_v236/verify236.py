"""Recompute aggregate stage arithmetic and clustered estimates from anonymous moments."""
from pathlib import Path
import json,gzip,base64,hashlib
import numpy as np
from scipy.stats import t
R=Path(__file__).resolve().parent/'results'
def main():
 r=json.loads((R/'receipt.json').read_text());raw=b''.join(base64.b64decode(x.read_bytes()) for x in sorted(R.glob('replay.part*')))
 assert hashlib.sha256(raw).hexdigest()==r['replay_sha256'];v=json.loads(gzip.decompress(raw))
 ns=0;nv=0
 for k,a in v['stage'].items():
  assert sum(z['units'] for z in a['class_counts'].values())==a['status_known_units'],k
  for cl,z in a['class_counts'].items():
   assert 0<=z['strict']<=z['species_unit_incidences'] and z['units']<=z['species_unit_incidences']
   assert np.isclose(z['mean_strict'],z['strict']/z['units'])
  for name,z in a['paired'].items():
   n=z['n'];u=z['sum']/n;se=t.ppf(.975,n-1)*np.sqrt(max(0,(z['sum2']-z['sum']**2/n)/(n-1))/n)
   assert np.isclose(u,z['mean']) and np.allclose([u-se,u+se],z['ci']), (k,name)
  ns+=1
 for k,m in v['moments'].items():
  xx=np.array(m['xx']);xy=np.array(m['xy']);iv=np.linalg.inv(xx);b=np.linalg.solve(xx,xy);c=v['models'][k]['coef']
  for i,a in enumerate(m['terms']):
   for j,y in enumerate(m['outcomes']):
    z=c[a][y];assert np.isclose(z['beta'],b[i,j],rtol=1e-7,atol=1e-8),(k,a,y)
    for cl,G in m['clusters'].items():
     M=np.array(m['meat'][cl][j]);h=t.ppf(.975,G-1)*np.sqrt(max(0,(iv@M@iv)[i,i]*G/(G-1)))
     assert np.allclose(z[cl],[b[i,j]-h,b[i,j]+h],rtol=1e-6,atol=1e-7),(k,a,y,cl)
    if y.startswith('delta_'):
     a0=m['outcomes'][0]
     y2=y[len('delta_'+a0+'_'):]
     assert y2 in m['outcomes'] and np.isclose(b[i,j],b[i,0]-b[i,m['outcomes'].index(y2)]),(k,y)
  nv+=1
 assert ns==r['stage_panels'] and nv==r['fits']
 out={'verified_stage_panels':ns,'verified_fitted_models':nv,'total_model_attempts':r['attempts'],'native':v['receipt']['native'],'scope':'Aggregate stage inventory and model replay; not owner raw-data rerun.'}
 Path('b_v236_verified.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
if __name__=='__main__':main()
