"""Re-evaluate aggregate fits and cluster CIs; no private observations in Git."""
import json,gzip,pathlib
import numpy as np
from scipy.stats import t
P=pathlib.Path(__file__).parent/'results'
s=json.loads((P/'support.json').read_text());b=json.loads((P/'bridge.json').read_text())
r=json.loads(gzip.decompress(b''.join(x.read_bytes() for x in sorted(P.glob('models.json.gz.part*')))))
assert s['native_roster_islands']==425
s=s['support']
assert sum(s[str(k)]['fixed_rows'] for k in [250,500])==5424
for k in ['250','500']:
 assert s[k]['disjoint_observed_rows']==0
 assert s[k]['observed_pair_rows']<=s[k]['fixed_rows']
 assert b[k]['disjoint_both_FD']['records']<=b[k]['disjoint']['records']<=b[k]['cross_island']['records']<=b[k]['all']['records']
for k,z in s.items():
 if k not in ['visitation','explicit_pollination']:continue
 assert z['same_genus']['dyads']<=z['all']['dyads']
 assert z['sister']['dyads']<=z['same_genus']['dyads']
 for v in z['axes'].values():assert v['dyads']<=z['all']['dyads']
assert len(r['models'])==r['models_attempted']
assert len(r['moments'])==r['models_fitted']
for v in r['descriptive'].values():
 m=v['equal_island_means']
 assert np.isclose(m['alpha']+m['beta'],m['cross'])
 assert np.isclose(m['beta']-m['null_beta'],m['excess_beta'])
for key,z in r['models'].items():
 if z['status']!='fit':
  assert key not in r['moments'];continue
 m=r['moments'][key];xx=np.array(m['xx']);xy=np.array(m['xy']);inv=np.linalg.inv(xx);coef=np.linalg.solve(xx,xy)
 assert z['blocks']>=8 and z['studies']>=8 and z['networks']>=20
 for term,c in z['coefficients'].items():
  i=m['columns'].index(term)
  for scope,v in c.items():
   g=m['clusters'][scope];meat=np.array(m['meat'][scope]);V=inv@meat@inv*g/(g-1)
   se=np.sqrt(max(0,V[i,i]));be=coef[i];crit=t.ppf(.975,g-1)
   assert np.isclose(v['beta'],be) and np.isclose(v['se'],se)
   assert np.allclose(v['ci'],[be-crit*se,be+crit*se])
   if se>0:assert np.isclose(v['p'],2*t.sf(abs(be/se),g-1))
for key,z in r['models'].items():
 if not key.endswith('/alpha_minus_beta') or z['status']!='fit':continue
 stem=key.rsplit('/',1)[0]
 def raw(k):
  a=r['models'][stem+'/'+k];return a['coefficients']['background_FD']['geographic']['beta']*a['outcome_sd']
 assert np.isclose(raw('alpha_minus_beta'),raw('alpha')-raw('beta'))
print(f"PASS v184: frozen 5,424 rows; {r['models_attempted']} models attempted, {r['models_fitted']} aggregate estimates independently replayed; direct geographic support retained.")
