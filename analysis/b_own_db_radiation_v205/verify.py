"""Replay all selected aggregate models; verify standardized effects, both
cluster intervals and paired signed response contrasts, not private joins."""
import json,gzip,pathlib,sys
import numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
def check(v):
 assert sum(x['status']=='fit' for x in v['results'].values())==len(v['moments'])
 for k,m in v['moments'].items():
  q=v['results'][k];X=np.array(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
  for f,ys in q['coefficients'].items():
   j=m['terms'].index(f)
   for y,s in ys.items():
    i=m['outcomes'].index(y);b=B[j,i];assert np.isclose(b,s['beta'],atol=1e-8),(k,f,y)
    for scope,H in m['meat'].items():
     G=m['clusters'][scope];se=np.sqrt(max(0,(V@H[i]@V)[j,j]*G/(G-1)));w=t.ppf(.975,G-1)*se
     assert np.allclose(s[scope],[b-w,b+w],atol=1e-8),(k,f,y,scope)
  for i,y in enumerate(m['outcomes']):
   if '_minus_' in y:
    f,g=y.split('_minus_');assert np.allclose(B[:,i],B[:,m['outcomes'].index(f)]-B[:,m['outcomes'].index(g)],atol=1e-8),(k,y)
 return len(v['moments'])
if __name__=='__main__':
 if len(sys.argv)>1:
  o=pathlib.Path(sys.argv[1]);n=0
  for k in ['macro','geo','conditional']:
   v=json.load(gzip.open(o/(k+'_results.json.gz'),'rt'));c=check(v);print(k,c,'PASS');n+=c
  print('All',n,'PASS')
 else:
  v=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(p.glob('primary_replay.part*')))));r=json.loads((p/'receipt.json').read_text())
  assert r['receipt']['observed_links']==20353 and r['receipt']['native_species']==51881 and r['receipt']['assays']['expanded_af']['species']==558
  assert check(v)==r['github_fits'];print('Selected',r['github_fits'],'PASS')
