from pathlib import Path
import hashlib,json
import pandas as pd,numpy as np
p=Path(__file__).parent
for l in (p/'SHA256SUMS').read_text().splitlines():
 h,n=l.split();assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
s=pd.read_csv(p/'results/SUPPORT.csv');r=pd.read_csv(p/'results/RESULTS.csv');e=pd.read_csv(p/'results/EXPOSURE.csv');f=pd.read_csv(p/'results/FAMILY_ATTRIBUTION.csv');d=json.loads((p/'results/DECISION.json').read_text())
assert d['reference_species']==2234 and d['taxonomy_known']==2225 and d['fab_species']==310 and d['fab_genera']==97 and d['fab_profiles']==37
assert d['matched_pairs']==472 and d['matched_draws']==112902 and not d['area_tested'] and not d['tropical_tested']
assert s.all_draws.eq(472*32).all()
assert s[['no_fab','remaining_lt2','control_lt3','valid']].sum(axis=1).eq(s.all_draws).all()
assert s.retained_draws.le(s.valid).all()
assert s.support.eq((s.islands>=100)&(s[['blocks','sources']].min(axis=1)>=20)).all()
assert e[['species','genera','profile_mass']].min().min()>=0 and e[['species','genera','profile_mass']].max().max()<=1
for side,t in r.groupby('side'):
 v=t.set_index('metric').estimate
 for m in ['iso','giant']:np.testing.assert_allclose(v['excess_'+m],v['fab_'+m]-v['ctrl_'+m],atol=1e-9)
 q=t[t.metric.isin(['excess_iso','excess_giant'])]
 assert d['decisions'][side]==bool(s.loc[s.side.eq(side),'support'].item() and len(q)==2 and (q.estimate>=2).all() and (q.lower>0).all())
 assert v.controls>=3 and v.removed_species>=v.removed_genera and v.removed_species>=v.removed_profiles
np.testing.assert_allclose(f.net_pp,f.plus_pp-f.minus_pp,atol=1e-9)
old=p.parent/'b_connectivity_v56'/'results'/'GENERA.csv'
if not old.exists():old=p.parents[1]/'v56/code/results/GENERA.csv'
g=pd.read_csv(old)
np.testing.assert_allclose(f[['plus_pp','minus_pp','net_pp']].sum(),g[['plus_pp','minus_pp','net_pp']].sum(),atol=1e-9)
print('Replay support, control attrition, decisions, family budgets, and hashes verified.')
