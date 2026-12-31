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
assert s['native_rows']==150531 and s['native_local_islands']<=425
for k in ('context_rows','islands'):
 assert s['thresholds']['strict'][k]<=s['thresholds']['moderate'][k]
for panel,t in s['thresholds']['strict']['panels'].items():
 w=s['thresholds']['moderate']['panels'][panel]
 assert t['rows']<=w['rows'] and t['islands']<=w['islands']
 for mode in ('strict','moderate'):
  k=f'{mode}/{panel}/shared_'
  assert r['models'][k+'pool']['support']==r['models'][k+'portfolio']['support']==r['models'][k+'joint']['support']
  k=f'{mode}/{panel}/'
  assert r['models'][k+'assurance']['support']==r['models'][k+'reduced_assurance']['support']==r['models'][k+'size_assurance']['support']
from pool import pool_context
import pandas as pd
n=pd.DataFrame({'island_id':['i']*4,'genus':['A','B','C','D'],'species':['A a','B b','C c','D d']})
l=pd.DataFrame({'island_id':['i']*5,'genus':['A','A','B','B','C'],'species':['A a','A a','B b','B b','C c'],'visitor_key':['x','y','y','z','w'],'study':['s1','s1','s2','s2','s3']})
reg={'x':'bee','y':'bee','z':'fly','w':'fly'}
q=pool_context(n,l,reg).set_index('genus')
assert q.loc['A','visitors']==3 and q.loc['A','plants']==2 and q.loc['A','genera']==2
assert np.isclose(q.loc['A','pool_simp'],1/3) and np.isclose(q.loc['A','pool_coverage'],2/3)
assert q.loc['D','visitors']==4 and q.loc['D','plants']==3 and np.isclose(q.loc['D','pool_simp'],1/3)
print('PASS',r['fitted'],'aggregate models, response contrasts, nested support, shared carriers and synthetic exact nonfocal pool arithmetic.')
