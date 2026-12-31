"""Reconstruct all published aggregate coefficients, cluster CIs and response contrasts."""
import pathlib,json,gzip
import numpy as np
from scipy.stats import t
P=pathlib.Path(__file__).parent/'results'
s=json.loads((P/'support.json').read_text());assert s['native_islands']==425 and s['native_species']==51881
a=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(P.glob('replay.gz.part*')))))
r=a['result'];m=a['moments'];assert len(r['models'])==r['attempted'] and len(m)==r['fitted']
for k,v in r['models'].items():
 assert (v['status']=='fit')==(k in m)
 if k not in m:continue
 M=m[k];B=np.linalg.solve(M['xx'],M['xy']);o=M['outcomes']
 for term,z in v['coefficients'].items():
  j=M['terms'].index(term)
  for i,y in enumerate(o):
   q=z[y];b=B[j,i];assert np.isclose(b,q['beta'],atol=1e-9)
   for scope,V in M['contracted_meat'][term].items():
    G=M['clusters'][scope];se=np.sqrt(max(0,V[i]*G/(G-1)));w=t.ppf(.975,G-1)*se
    assert np.allclose(q[scope],[b-w,b+w],atol=1e-8)
   if '_minus_' in y:
    x,h=y.split('_minus_');assert np.allclose(B[:,i],B[:,o.index(x)]-B[:,o.index(h)],atol=1e-8)
for panel,v in s['panels'].items():
 for lab in ['projected','projected_assurance','local']:
  assert v[lab]['rows']<=v['all']['rows'] and v[lab]['species_island_rows']<=v['all']['species_island_rows']
 for src in ['projected','local']:
  key=f'{panel}/matched_sources/{src}_concentration'
  if key in r['models']:
   peer=f'{panel}/matched_sources/'+('local' if src=='projected' else 'projected')+'_concentration'
   assert r['models'][key]['support']==r['models'][peer]['support']
print('PASS',r['fitted'],'aggregate model coefficients, cluster confidence intervals, same-support outcome contrasts and matched source carriers.')
