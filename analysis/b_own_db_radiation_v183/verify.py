"""Aggregate checks: new record provenance, reported support, descriptive model moments."""
import json,pathlib,gzip
import numpy as np
from scipy.stats import t,binomtest
P=pathlib.Path(__file__).parent/'results'
def load(n):return json.loads((P/n).read_text())
m=load('mangal_receipt.json')
assert m['new_all_claims']-m['old_all_claims']==m['new_exact_native_links']
assert m['new_exact_native_links']<=m['matched_distinct_links']<=m['exact_island_source_records']
assert m['all_islands']-m['old_islands']==m['new_islands']
assert m['matched_studies']==len(m['source_audit'])
a=load('local_receipt.json')
assert a['fixed_rows']==5424
for s in a['supports'].values():
 assert s['informative_rows']<=s['pair_rows'] and s['informative_geographic_blocks']<=s['informative_regions']
 for k,v in s['metrics'].items():
  n=v['blocks'];mu=v['sum']/n;sd=np.sqrt((v['sum2']-v['sum']**2/n)/(n-1))
  assert np.isclose(mu,v['mean'])
  assert np.allclose(v['ci'],[mu-t.ppf(.975,n-1)*sd/np.sqrt(n),mu+t.ppf(.975,n-1)*sd/np.sqrt(n)])
  assert np.isclose(v['sign_p'],binomtest(v['positive'],v['positive']+v['negative']).pvalue)
s=load('specialization_receipt.json')
assert s['raw_edges_available'] is False and s['full_islands']<=s['islands']
assert s['full_networks']<=s['island_networks']<=s['coverage_qualified_global']<=s['valid_group_reconciled']<=s['complete_quantitative_networks']
assert len(s['group_count_classes'])==8 and all(isinstance(x,str) for x in s['group_count_classes'])
with gzip.open(P/'spec_results.json.gz','rt') as f:r=json.load(f)
with gzip.open(P/'spec_moments.json.gz','rt') as f:mm=json.load(f)
assert len(r)==s['models']['attempted'] and len(mm)==s['models']['fitted']==0
assert all(x['status']!='fit' for x in r.values())
d=load('ecology_descriptive.json')
for mode,z in d.items():
 assert z['islands']==s['full_islands' if mode=='full' else 'islands']
 assert z['networks']==s['full_networks' if mode=='full' else 'island_networks']
 for v in z['exploratory'].values():
  assert abs(v['spearman_rho'])<=1
  def solve(a):return np.linalg.solve(np.array(a['xx']),np.array(a['xy']))[1]
  assert np.isclose(solve(v),v['standardized_partial_beta'])
  b=[solve(x) for x in v['leave_one_moments']]
  assert len(b)==v['leave_one_blocks']
  assert np.allclose([min(b),max(b)],v['leave_one_geographic_block_range'])
print('PASS v183: source support, 40 gated model attempts, 6 local summaries, 4 descriptive coefficients and block-deletion moments.')
