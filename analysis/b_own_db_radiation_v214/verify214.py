"""Recompute all fitted coefficients, clustered intervals, and signed
response contrasts from compact, non-identifying sufficient statistics."""
import pathlib,json,gzip,base64
import numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
def main():
 v=json.loads(gzip.decompress(b''.join(base64.b64decode(f.read_bytes()) for f in sorted(p.glob('replay.part*')))))
 receipt=v['receipt'];res=v['results'];mom=v['moments']
 assert sum(x['status']=='fit' for x in res.values())==len(mom)==receipt['fits']
 assert receipt['integration']['named_after']==receipt['integration']['named_base_v213']+receipt['integration']['new_named_edges']
 assert receipt['integration']['ant_only_native_positive']<=receipt['integration']['ant_only_positive']
 out={}
 for k,m in mom.items():
  q=res[k];X=np.asarray(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
  out[k]={}
  for f,ys in q['coefficients'].items():
   j=m['terms'].index(f);out[k][f]={}
   for y,s in ys.items():
    i=m['outcomes'].index(y);b=float(B[j,i]);assert np.isclose(b,s['beta'],atol=1e-8),(k,f,y)
    out[k][f][y]={'beta':b}
    for scope,H in m['meat'].items():
     G=m['clusters'][scope];se=np.sqrt(max(0,(V@H[i]@V)[j,j]*G/(G-1)));w=t.ppf(.975,G-1)*se
     assert np.allclose(s[scope],[b-w,b+w],atol=1e-8),(k,f,y,scope)
     out[k][f][y][scope]=[float(b-w),float(b+w)]
  for i,y in enumerate(m['outcomes']):
   if '_minus_' in y:
    f,g=y.split('_minus_');assert np.allclose(B[:,i],B[:,m['outcomes'].index(f)]-B[:,m['outcomes'].index(g)],atol=1e-8),(k,y)
 pathlib.Path('b_v214_replay.json').write_text(json.dumps({'receipt':receipt,'recomputed':out},indent=2,allow_nan=False))
 print(len(mom),'fits independently recomputed and validated; no raw owner DB in runner')
if __name__=='__main__':main()
