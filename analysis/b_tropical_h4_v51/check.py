from pathlib import Path
import hashlib
import pandas as pd,numpy as np
p=Path(__file__).parent
for line in (p/'SHA256SUMS').read_text().splitlines():
    h,n=line.split();assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
a=pd.read_csv(p/'results/RESULTS.csv')
pred=pd.read_csv(p/'results/PREDICTION.csv');cov=pd.read_csv(p/'results/COVERAGE.csv');src=pd.read_csv(p/'results/TRAIT_SOURCE.csv')
assert len(pred)==16 and len(cov)==12 and len(a)==84
assert pred.n.groupby(pred.region).nunique().eq(1).all()
assert pred.groupby('region').n.first().to_dict()=={'tropical':11187,'northern_midlatitude':131971}
assert cov.genus_any_coverage.between(0,1).all() and cov.raw_species_coverage.between(0,1).all()
assert pred.log_loss.ge(0).all() and pred.brier.between(0,1).all()
assert set(cov.trait)=={'dispersal','growth','wood','compatibility','mating','autonomy'}
for (reg,grp),d in a.groupby(['region','holdout']):
    d=d.set_index('metric');q=d.estimate
    assert d.islands.eq(106 if reg=='tropical' else 742).all()
    assert d.lower.le(d.estimate).all() and d.upper.ge(d.estimate).all()
    np.testing.assert_allclose(q.uniform_residual,4.477658877 if reg=='tropical' else .928098722,atol=1e-6)
    for m in ['baseline','compat_mating','autonomy','all_repro']:
        np.testing.assert_allclose(q[m+'_residual'],q.observed-q[m+'_expected'],atol=1e-9)
        np.testing.assert_allclose(q[m+'_increment'],q[m+'_expected']-q.baseline_expected,atol=1e-9)
        assert q[m+'_mcse']>=0
assert src.loc[src.trait.eq('expanded_dispersal'),'accepted_names'].item()==36911
prev=p.parent/'b_tropical_h4_v50'/'expanded'/'COVERAGE.csv'
if not prev.exists():prev=p.parents[1]/'v50/code/expanded/COVERAGE.csv'
old=pd.read_csv(prev).set_index(['region','trait']).sort_index()
new=cov[cov.trait.isin(['dispersal','growth','wood'])].set_index(['region','trait']).sort_index()
pd.testing.assert_frame_equal(old,new)
print('v51 aggregate panel, fixed cohort, v50 coverage, arithmetic, hashes and frozen null verified.')
