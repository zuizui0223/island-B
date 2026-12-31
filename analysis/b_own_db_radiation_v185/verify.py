"""Replay pooled estimates, confidence intervals and matched raw-scale decompositions."""
import gzip,json,pathlib,sys,importlib.util
import numpy as np
from scipy.stats import t
from portfolio_metrics import selftest
selftest()
P=pathlib.Path(__file__).parent/'results'
s=json.loads((P/'support.json').read_text())
r=json.loads(gzip.decompress(b''.join(x.read_bytes() for x in sorted(P.glob('models.json.gz.part*')))))
assert s['fixed_rows']==5424 and s['native_species']==51881 and s['native_islands']==425
for scope in ['visitation','explicit_pollination']:
 q=s['portfolio_support'];assert q[scope+'/degree3_null']['rows']<=q[scope+'/degree2_null']['rows']<=q[scope+'/degree2']['rows']<=q[scope+'/all']['rows']
for dist in ['250','500']:
 q=s['region_support'];assert q[dist+'/two']['rows']<=q[dist+'/one']['rows'] and q[dist+'/two']['blocks']<=q[dist+'/one']['blocks']
for kind in ['ecology','macro']:
 assert len(r[kind+'_models'])==r[kind+'_attempted']
 assert len(r[kind+'_moments'])==r[kind+'_fitted']
 for k,a in r[kind+'_models'].items():
  assert (a['status']=='fit')==(k in r[kind+'_moments'])
for k,m in r['ecology_moments'].items():
 a=r['ecology_models'][k];x=np.array(m['xx']);I=np.linalg.inv(x);b=np.linalg.solve(x,np.array(m['xy']))
 for term,h in a['coefficients'].items():
  j=m['columns'].index(term)
  for scope,v in h.items():
   g=m['clusters'][scope];V=I@np.array(m['meat'][scope])@I*g/(g-1);se=np.sqrt(max(0,V[j,j]));q=t.ppf(.975,g-1)
   assert np.isclose(v['beta'],b[j]) and np.isclose(v['se'],se)
   assert np.allclose(v['ci'],[b[j]-q*se,b[j]+q*se])
   if se>0:assert np.isclose(v['p'],2*t.sf(abs(b[j]/se),g-1))
spec=importlib.util.spec_from_file_location('v176_fit',P.parents[1]/'b_own_db_radiation_v176'/'fit.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
for k,m in r['macro_moments'].items():
 a=r['macro_models'][k];b=mod.stats(m)
 for term,h in b.items():
  for f,v in h.items():assert np.isclose(v,a['coefficients'][term][f])
# All raw minus reference residual slopes are exactly additive on same support.
e=r['ecology_models']
for k,a in e.items():
 if a['status']!='fit' or '/plant/' in k:continue
 if not '/excess_' in k:continue
 stem,axis=k.rsplit('/',1);axis=axis.removeprefix('excess_')
 keys=[stem+'/'+x+axis for x in ['', 'expected_', 'excess_']]
 if all(e.get(q,{}).get('status')=='fit' for q in keys):
  def raw(q):
   z=e[q];return z['outcome_sd']*z['coefficients']['background_FD']['geographic']['beta']
  assert np.isclose(raw(keys[0])-raw(keys[1]),raw(keys[2]),atol=1e-8)
for k,a in r['macro_models'].items():
 if not k.endswith('/contrast') or a['status']!='fit':continue
 stem=k.rsplit('/',1)[0]
 if all(r['macro_models'][stem+'/'+x]['status']=='fit' for x in ['geo','niche']):
  for term in r['macro_moments'][k]['columns']:
   b=[r['macro_models'][stem+'/'+x]['coefficients'][term]['beta'] for x in ['geo','niche','contrast']]
   assert np.isclose(b[0]-b[1],b[2],atol=1e-8)
print(f"PASS v185 synthetic finite-pool stress tests; {r['ecology_fitted']} ecological and {r['macro_fitted']} macro aggregate fits replayed; 5424 fixed rows")
z=json.loads(gzip.decompress(b''.join(x.read_bytes() for x in sorted(P.glob('reduced.json.gz.part*')))))
assert len(z['models'])==z['attempted'] and len(z['moments'])==z['fitted']
for k,m in z['moments'].items():
 a=z['models'][k];assert a['status']=='fit'
 for term,h in mod.stats(m).items():
  for f,v in h.items():assert np.isclose(v,a['coefficients'][term][f])
 if k.endswith('/contrast'):
  stem=k.rsplit('/',1)[0]
  if all(z['models'][stem+'/'+x]['status']=='fit' for x in ['geo','niche']):
   for term in m['columns']:
    a,b,c=[z['models'][stem+'/'+x]['coefficients'][term]['beta'] for x in ['geo','niche','contrast']]
    assert np.isclose(a-b,c,atol=1e-8)
q=json.loads((P/'region_diagnostic.json').read_text())
for k,v in q.items():
 b=np.linalg.solve(v['xx'],v['xy'])
 assert np.isclose(b[1],v['beta'])
 if k.endswith('/contrast'):
  stem=k.rsplit('/',1)[0]
  assert np.isclose(q[stem+'/geo']['beta']-q[stem+'/niche']['beta'],v['beta'])
print(f"PASS {z['fitted']} PCA sensitivity aggregate fits and {len(q)} equal-region descriptive slopes")
