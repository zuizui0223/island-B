from pathlib import Path
import hashlib
import numpy as np,pandas as pd
p=Path(__file__).parent
for line in (p/'SHA256SUMS').read_text().splitlines():
    h,n=line.split()
    assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
a=pd.read_csv(p/'AUDIT.csv');r=pd.read_csv(p/'RESULTS.csv');s=pd.read_csv(p/'PREDICTION.csv')
assert len(a)==2 and len(s)==8 and len(r)==48
assert a.islands.eq(0).all() and a.gate.eq('not_met').all()
for (reg,group),d in r.groupby(['region','holdout']):
    d=d.set_index('metric')
    assert d.islands.eq(106 if reg=='tropical' else 742).all()
    q=d.estimate
    np.testing.assert_allclose(q.uniform_residual,4.477658877 if reg=='tropical' else .928098722,atol=1e-6)
    np.testing.assert_allclose([q.observed-q.uniform,q.observed-q.baseline,q.observed-q.prevalence,q.prevalence-q.uniform,q.prevalence-q.baseline],
        q[['uniform_residual','baseline_residual','residual','increment','prevalence_increment']],atol=1e-9)
    assert d.lower.le(d.estimate).all() and d.upper.ge(d.estimate).all()
    assert 0<=q.movable_genus<=1 and 0<=q.movable_species<=1 and q.mcse>=0
b=pd.read_csv(p/'GIFT_ROSTER_AUDIT.csv')
assert len(b)==2 and b.islands.le(b.provisional_matches).all()
assert not b.native_independent.any() and not b.geometry_verified.any()
assert b.checklists_ok.le(b.checklists_attempted).all()
print('Verified aggregate identities, frozen panel sizes and non-independence gate. No protected input in CI.')
