import numpy as np
import pandas as pd
from run import stage1, fit, v65
rng=np.random.default_rng(79)
n=80
g=pd.DataFrame({'li':rng.normal(size=n),'la':rng.normal(size=n),'ln':rng.normal(size=n),'l3':np.repeat(['a','b'],40),'spatial_block':np.repeat(np.arange(20),4)})
for c in v65.PCS:g[c]=rng.normal(size=n)
y=(g.li+rng.normal(size=n)>.0).to_numpy(float)
X=np.column_stack([np.ones(n),g[['li','la','ln']+v65.PCS],pd.get_dummies(g.l3,drop_first=True,dtype=float)])
assert abs(stage1(g,y)-np.linalg.lstsq(X,y,rcond=None)[0][1])<1e-9
assert np.isnan(stage1(g,np.ones(n)))
d=pd.DataFrame({'genus':np.repeat(list('ABCDEFGHIJ'),2),'red':rng.uniform(size=20),'nbee':rng.integers(2,10,20),'disp':np.tile(['a','b'],10),'self_value':np.repeat([0.,1.],10)})
y=2*d.red.to_numpy()
z=fit(d,np.eye(len(d)),'red',['rich','disp','self'],y)
assert z['status']=='fit' and z['models']['0.5']['beta']>0
assert fit(d.iloc[:4],np.eye(4),'red',[],y[:4])['status']=='insufficient_taxa'
print('v79 stage1/GLS fixture pass')
