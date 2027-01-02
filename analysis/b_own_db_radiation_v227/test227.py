"""Self-contained checks for signed treatment contrast & direct paired effects."""
import numpy as np
def signed(a,b):
 assert np.all(np.asarray(a)>=0) and np.all(np.asarray(b)>=0)
 return (np.asarray(b)-np.asarray(a))/np.maximum(a,b)
assert np.allclose(signed([0,.2,.6],[.6,.6,.2]),[1,2/3,-2/3])
assert np.allclose(signed([0,2,6],[6,6,2]),signed([0,.2,.6],[.6,.6,.2]))
# Paired standardized outcomes: coefficients of the difference equal
# the difference of coefficients from identical rows/design.
rng=np.random.default_rng(227);a=rng.normal(size=(400,2));b=rng.normal(size=(400,2));X=np.c_[np.ones(400),a,a[:,0]*a[:,1]];Y=(b-b.mean(0))/b.std(0)
B=np.linalg.lstsq(X,np.c_[Y,Y[:,0]-Y[:,1]],rcond=None)[0];assert np.allclose(B[:,2],B[:,0]-B[:,1])
print('Signed contrast, scale invariance and paired coefficient tests passed.')
