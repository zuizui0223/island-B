import numpy as np,pandas as pd
from run import decompose
from ctmc import selftest
selftest()
names=[f'Plant sp{i}' for i in range(140)]
wd=pd.Series(np.array([1]*20+[0]*20+[1]*20+[0]*20+[1]*30+[0]*30,float),index=names)
m=pd.Series(np.array([.8]*20+[.2]*20+[.4]*20+[.4]*20+[.5]*60),index=names)
q=pd.DataFrame({'genus':['Genus'+str(i) for i in range(140)]},index=names)
s=pd.concat([pd.DataFrame({'u':f'u{i}','sp':names[:80],'end':[True]*40+[False]*40}) for i in range(15)])
pool={f'u{i}':pd.DataFrame({'sp':names[80:],'wide':[False]*30+[True]*30}) for i in range(15)}
reg=pd.Series({f'u{i}':str(i%6) for i in range(15)})
data=dict(q=q,wd=wd,strict=wd,s=s,c=pd.DataFrame(),pool=pool,K=pd.Series(True,index=names),at=pd.DataFrame({'km':1000},index=reg.index),reg=reg,ages=pd.Series(5.,index=reg.index))
rows,cv,p=decompose(data,m,pd.Series(10.,index=names),'fixture')
assert len(p)==15 and len(cv)==15
assert np.allclose(p.L+p.W,p['T'])
assert np.allclose(p.L,10)
assert np.allclose(p['T'],-100)
print('decomposition identity and matched-support fixture PASS')
