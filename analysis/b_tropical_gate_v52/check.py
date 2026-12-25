from pathlib import Path
import hashlib
import numpy as np,pandas as pd
p=Path(__file__).parent
for line in (p/'SHA256SUMS').read_text().splitlines():
    h,n=line.split();assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
a=pd.read_csv(p/'results/RESULTS.csv');d=pd.read_csv(p/'results/DIAGNOSTICS.csv');b=pd.read_csv(p/'results/BALANCE.csv')
assert len(a)==30 and len(d)==2 and len(b)==8
assert d.targets_total.eq(106).all() and d.north_unique.le(742).all()
assert d.targets_valid.le(106).all() and d.targets_90pct_valid.le(d.targets_valid).all()
assert (d.valid_draws<=d.attempts).all() and d.attempts.le(106*64).all()
assert d.validity_gate.eq((d.targets_90pct_valid/106>=.85)&(d.targets_valid>=30)&(d[['tropical_blocks','tropical_sources','northern_blocks','northern_sources']].min(axis=1)>=10)).all()
for m,g in a.groupby('mode'):
    q=g.pivot(index='metric',columns='arm',values='estimate')
    np.testing.assert_allclose(q.contrast,q.tropical-q.north_thinned,atol=1e-9)
    for arm in q.columns:
        for typ in ['genus','species']:np.testing.assert_allclose(q.at[typ+'_residual',arm],q.at['observed',arm]-q.at[typ+'_null',arm],atol=1e-9)
    assert (g.lower<=g.upper).all()
    if d.set_index('mode').at[m,'targets_valid']==106:np.testing.assert_allclose(q.at['genus_residual','tropical'],4.477658877,atol=1e-6)
q=b[(b['mode']=='counts')&b.metric.isin(['N','n'])];np.testing.assert_allclose(q.tropical,q.thinned_north,atol=1e-12)
c=a[(a.metric=='genus_residual')&(a.arm=='contrast')];n=a[(a.metric=='genus_residual')&(a.arm=='north_thinned')]
decision='inconclusive'
if d.validity_gate.all() and (c.estimate>=2).all() and (c.lower>0).all():decision='robust_to_random_depth'
elif d.validity_gate.all() and (c.lower>=-2).all() and (c.upper<=2).all() and (n.lower>0).all():decision='artifact_compatible'
assert (p/'results/DECISION.txt').read_text().strip()==decision
print('Fixed gate, coverage/count balance, aggregates, frozen endpoint and hashes verified:',decision)
