"""Recompute source-component aggregate inference; no protected rows in CI."""
import json, math, pathlib
from scipy.stats import t
base=pathlib.Path(__file__).resolve().parent
data=json.loads((base/'moments.json').read_text())
a=data['audit'];assert data['source']['interactions']==623476 and data['source']['flower_counts']==199692
assert data['source']['flower_blob']=='8543e446a53f3b7cffece76e1699489e7169f7fd'
assert a['rare_island_positive_rows']<=a['rare_positive_rows']<=a['positive_focal_rows']<=a['census_focal_rows']
assert a['rare_compatible_rows']<=a['rare_census_rows']<=a['census_focal_rows']
assert a['rare_island_census_rows']<=a['rare_census_rows']
rows=[]
for x in data['fits']:
 n=x['n'];assert 0<=x['positive']<=n<=x['eligible_components']
 assert x['fit_rows']<=x['eligible_rows']
 assert x['ss']>=0 and (n==0 or x['ss']>=x['sum']**2/n-1e-8)
 # Require five source components for exploratory inferential reporting. Fewer = descriptive or unavailable.
 status='estimable_exploratory' if n>=5 else ('limited_sources' if n else 'nonestimable')
 est=x['sum']/n if n else None
 ci=None;p=None
 if n>=5:
  var=max(0,(x['ss']-x['sum']**2/n)/(n-1));se=math.sqrt(var/n)
  if se>0:
   q=t.ppf(.975,n-1);ci=[est-q*se,est+q*se];p=2*t.sf(abs(est/se),n-1)
 rows.append({**x,'status':status,'mean_slope':est,'ci95':ci,'p':p})
paired=[]
for x in data.get('paired_census',[]):
 n=x['n'];assert 0<=x['positive']<=n<=x['contexts']
 est=x['sum']/n if n else None
 ci=None
 if n>=5:
  se=math.sqrt(max(0,(x['ss']-x['sum']**2/n)/(n-1)/n))
  if se>0:
   q=t.ppf(.975,n-1);ci=[est-q*se,est+q*se]
 paired.append({**x,'mean_difference':est,'ci95':ci,'status':'exploratory' if n>=5 else 'limited_sources' if n else 'nonestimable'})
out={'paired_census':paired,'audit':a,'source':data['source'],'resource_descriptives':data['resource_descriptives'],'fits':rows,'claim':'Conditional documented positive visit count, not effort-standardized visitation rate; compatible flower-supply proxy uses other dates. No pollen deposition or causal effects.'}
(base/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(json.dumps(a,indent=2)); print('direct census',json.dumps(paired))
for x in rows:
 if x['geo']=='all' and x['rarity'] in ('rare','all') and x['scope']=='transect_random':
  print(x['gate'],x['rarity'],x['endpoint'],'sources',x['n'],'rows',x['fit_rows'],'status',x['status'],'estimate',x['mean_slope'],'CI',x['ci95'])
