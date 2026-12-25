from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
p=Path(__file__).parent
for l in (p/'SHA256SUMS').read_text().splitlines():
 h,n=l.split();assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
r=pd.read_csv(p/'results/ATTRIBUTION.csv').set_index('metric');v=r.estimate
pr=pd.read_csv(p/'results/PROFILES.csv');g=pd.read_csv(p/'results/GENERA.csv');s=json.loads((p/'results/SUPPORT.json').read_text())
assert s['islands']==472 and s['blocks']==23 and s['sources']==29 and s['matches']==112902 and not s['area_tested'] and not s['tropical_tested']
assert len(pr)==100 and pr.profile_id.is_unique and pr.global_carriers.sum()==2234
np.testing.assert_allclose(v.total_net,1.1161614667177844,atol=1e-6)
for key in ['plus','minus','net']:
 np.testing.assert_allclose(v['shared_'+key],sum(v[x+'_'+key] for x in ['draw_only','recorded_absence']),atol=1e-9)
 np.testing.assert_allclose(v['shared_'+key],sum(v[x+'_'+key] for x in ['axis_flower_primary_color','axis_floral_form','axis_floral_symmetry']),atol=1e-9)
 np.testing.assert_allclose(v['shared_'+key],sum(v[x+'_'+key] for x in ['neighbor_profile_present','genus_present','genus_absent']),atol=1e-9)
np.testing.assert_allclose(v.total_net,v.shared_net+v.exclusive_net,atol=1e-9)
np.testing.assert_allclose(pr.net_pp.sum(),v.total_net,atol=1e-9)
np.testing.assert_allclose(pr.net_pp,pr.island_isolate_pp-pr.donor_isolate_pp,atol=1e-9)
np.testing.assert_allclose(g.net_pp.sum(),v.genus_present_net+v.genus_absent_net,atol=1e-9)
assert g[g.genus!='OTHER_SUPPRESSED'].islands.ge(10).all()
assert r.lower.le(r.upper).all()
print('Exact v55 replay, mass budgets, genus suppression and aggregate hashes verified.')
