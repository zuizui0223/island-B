from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
from cluster_fit import cluster_ols, fit
import run
p=Path(__file__).parent
# Cross-check both implementations on synthetic multi-region, unbalanced clusters.
rng=np.random.default_rng(5801)
n=500
g=rng.integers(0,35,n)
X=np.column_stack([np.ones(n),rng.normal(size=(n,7))])
y=X@rng.normal(size=8)+rng.normal(size=35)[g]+rng.normal(size=n)
b,lo,hi=cluster_ols(y,X,g)
r=sm.OLS(y,X).fit(cov_type='cluster',cov_kwds={'groups':g},use_t=True)
np.testing.assert_allclose(b,r.params,rtol=1e-10,atol=1e-10)
np.testing.assert_allclose(np.column_stack([lo,hi]),r.conf_int(),rtol=1e-10,atol=1e-10)
d=pd.DataFrame(X[:,1:],columns=['li','la','ln']+run.PCS)
d['y']=y/100; d['spatial_block']=g; d['analysis_regime']=rng.choice(run.REGIONS,n)
for sample in [d,d[d.analysis_regime.eq(run.REGIONS[0])]]:
    a,b=run.fit(sample,'y'),fit(sample,'y')
    for k in a: np.testing.assert_allclose(a[k],b[k],rtol=1e-9,atol=1e-9)
# The frozen decision applies only to pooled 30+ support.
for name,n,G,pass_gate in [('NATIVE.csv',347,90,True),('NATIVE_100.csv',224,64,False)]:
    d=pd.read_csv(p/name); q=d[d.region.eq('pooled')].set_index('outcome')
    assert q.loc['legume_all','islands']==n and q.loc['legume_all','blocks']==G
    assert bool(q.loc['legume_all','upper']<0)==pass_gate
    assert q.loc['bilateral','lower']<-1 and q.loc['bilateral','upper']>0
    for reg,rows in d.groupby('region'):
        z=rows.set_index('outcome').estimate_pp
        assert abs(z.bilateral-z.bilateral_legume-z.bilateral_nonlegume)<2e-5
    assert (d.lower<=d.estimate_pp).all() and (d.estimate_pp<=d.upper).all()
s=pd.read_csv(p/'STATUS_SUPPORT.csv')
assert s.groupby('min_species').islands.sum().to_dict()=={30:347,100:224}
assert s.mean_known_fraction.between(0,1).all()
print('PASS: statsmodels cluster equivalence, aggregate identities and frozen decision. No private-input rerun in CI.')
