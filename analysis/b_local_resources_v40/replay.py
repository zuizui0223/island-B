"""Verify anonymous aggregates and reconstruct identified bounds, not sampling confidence intervals."""
import json, pathlib
from scipy.stats import t
from math import sqrt
p=pathlib.Path(__file__).resolve().parent
j=json.loads((p/'moments.json').read_text())
coverage=j['coverage'];assert coverage['archived_complete']==2214
def ci(x):
 n=x['n'];mu=x['sum']/n
 assert 0<=x['negative_components']<=n
 assert x['ss']>=x['sum']**2/n-1e-8
 if n<5:return None
 se=sqrt(max(0,(x['ss']-x['sum']**2/n)/(n-1)/n))
 z=t.ppf(.975,n-1)
 return [mu-z*se,mu+z*se]
rows=[]
for r in j['analysis']:
 assert r['rare_positive']<=r['rare_rows']<=r['census_rows']
 assert r['rare_compatible']<=r['rare_rows']
 assert r['rare_rows']+r['nonrare_rows']+r['unresolved_rows']==r['census_rows']
 assert r['paired_components']<=r['rare_sources']
 m=r['moments']
 values={}
 for x in ['near','share','full']:
  if not m:continue
  l,u=m[x+'_lo'],m[x+'_hi']
  assert l['n']==u['n']==r['paired_components'] and l['sum']<=u['sum']+1e-9
  values[x]={'identification_bounds':[l['sum']/l['n'],u['sum']/u['n']],'lower_endpoint_exploratory_ci':ci(l),'upper_endpoint_exploratory_ci':ci(u)}
 rows.append({**{k:v for k,v in r.items() if k!='moments'},'bounds':values,'visitation_rate':'nonestimable_no_plant_time','rare_visitor_compatibility':'nonestimable' if not r['rare_compatible'] else 'descriptive'})
out={'coverage':coverage,'results':rows}
(p/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
for r in rows:
 if r['gate']=='primary':
  print(r['panel'],r['geo'],r['census_rows'],r['rare_rows'],r['rare_positive'],r['paired_components'],r['bounds'])
