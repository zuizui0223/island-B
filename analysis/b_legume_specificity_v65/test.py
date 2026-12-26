import numpy as np,pandas as pd,statsmodels.api as sm
from run import design,wfit,families,PCS
rng=np.random.default_rng(65);n=120
geo=pd.DataFrame({'li':rng.normal(size=n),'la':rng.normal(size=n),'ln':rng.normal(size=n),'spatial_block':np.repeat(np.arange(30),4),'analysis_regime':'tropical','N':100},index=np.arange(n))
for p in PCS:geo[p]=rng.normal(size=n)
o=pd.DataFrame([(i,('Fabaceae' if k<20 else 'f'+str(k%8))) for i in geo.index for k in range(100)],columns=['island_id','wfam'])
a,b=families(o,geo);assert len(a)>0 and b.iloc[0].islands==120
d=pd.DataFrame([(i,'g'+str(k%25),'m'+str((i+k)%4),rng.binomial(1,.5)) for i in geo.index for k in range(30)],columns=['island_id','g','mode','y'])
d['spatial_block']=d.island_id.map(geo.spatial_block)
X=design(geo)[d.island_id]
for mode in [False,True]:
    for lin in [False,True]:
        z=X.copy()
        if mode:z=np.column_stack([z,pd.get_dummies(d['mode'],drop_first=True,dtype=float)])
        if lin:z=np.column_stack([z,pd.get_dummies(d.g,drop_first=True,dtype=float)])
        r=sm.WLS(100*d.y,z,weights=np.ones(len(d))/30).fit(cov_type='cluster',cov_kwds={'groups':d.spatial_block},use_t=True)
        v=wfit(d,X,mode,lin)
        np.testing.assert_allclose(v[0],r.params.iloc[1],atol=1e-8)
        np.testing.assert_allclose(v[1:3],r.conf_int().iloc[1],atol=1e-8)
print('synthetic parity passed')
