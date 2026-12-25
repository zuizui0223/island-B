from pathlib import Path
import hashlib
import pandas as pd,numpy as np
p=Path(__file__).parent
for line in (p/'SHA256SUMS').read_text().splitlines():
    h,n=line.split();assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
for sub in ['gift','expanded']:
    a=pd.read_csv(p/sub/'RESULTS.csv')
    pred=pd.read_csv(p/sub/'PREDICTION.csv');cov=pd.read_csv(p/sub/'COVERAGE.csv');src=pd.read_csv(p/sub/'TRAIT_SOURCE.csv')
    assert len(pred)==16 and len(cov)==6 and len(a)==84
    assert pred.n.groupby(pred.region).nunique().eq(1).all()
    assert pred.groupby('region').n.first().to_dict()=={'tropical':11187,'northern_midlatitude':131971}
    assert cov.genus_any_coverage.between(0,1).all() and cov.raw_species_coverage.between(0,1).all()
    assert pred.log_loss.ge(0).all() and pred.brier.between(0,1).all()
    for (reg,grp),d in a.groupby(['region','holdout']):
        d=d.set_index('metric');q=d.estimate
        assert d.islands.eq(106 if reg=='tropical' else 742).all()
        assert d.lower.le(d.estimate).all() and d.upper.ge(d.estimate).all()
        np.testing.assert_allclose(q.uniform_residual,4.477658877 if reg=='tropical' else .928098722,atol=1e-6)
        for m in ['coverage_only','dispersal','growth_wood','combined']:
            np.testing.assert_allclose(q[m+'_residual'],q.observed-q[m+'_expected'],atol=1e-9)
            np.testing.assert_allclose(q[m+'_increment'],q[m+'_expected']-q.coverage_only_expected,atol=1e-9)
            assert q[m+'_mcse']>=0
    assert src.loc[src.trait.eq('dispersal'),'accepted_names'].item()==8632
    if sub=='expanded':assert src.loc[src.trait.eq('expanded_dispersal'),'accepted_names'].item()==36911
g=pd.read_csv(p/'gift/COVERAGE.csv').set_index(['region','trait']);e=pd.read_csv(p/'expanded/COVERAGE.csv').set_index(['region','trait'])
assert (e.xs('dispersal',level='trait').raw_species_coverage>g.xs('dispersal',level='trait').raw_species_coverage).all()
pd.testing.assert_frame_equal(e[e.index.get_level_values('trait')!='dispersal'],g[g.index.get_level_values('trait')!='dispersal'])
print('Both v50 aggregate panels, coverage, arithmetic, and frozen null verified.')
