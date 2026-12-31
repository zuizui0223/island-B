"""Observed partner portfolio stress tests; categorical guilds, not pollination efficiency."""
import itertools, math
from functools import lru_cache
import numpy as np
def metrics(c):
 c=np.asarray(c,dtype=float);k=c.sum();g=(c>0).sum()
 assert k>=1
 # proportion of positively recorded identities with a second identity in its guild
 redundancy=1-(c==1).sum()/k
 # share of observed identities remaining under deletion of the largest guild
 between=1-c.max()/k
 # expected fraction of represented guilds retained if floor(k/2) identities removed
 # finite population random removal, no rewiring; each identity equally weighted
 r=int(k)//2
 retained=np.ones(len(c))
 for j,x in enumerate(c.astype(int)):
  if x==0:retained[j]=0
  elif x<=r:retained[j]=1-math.comb(r,x)/math.comb(int(k),x)
 retention=retained.sum()/g
 return np.array([redundancy,between,retention])
@lru_cache(maxsize=20000)
def expected(pool,k):
 # Exact finite-pool expected value of redundancy; fixed observed degree.
 # Expected worst-guild survival and half-removal retention from deterministic
 # seeded hypergeometric draws. These are reference portfolios, not observed links.
 pool=np.array(pool,dtype=int);N=pool.sum()
 if k>N:return (np.nan,)*3
 if k==1:return (0.,0.,1.)
 from scipy.stats import hypergeom
 singleton=hypergeom.pmf(1,N,pool,k).sum()
 x=np.random.default_rng(185).multivariate_hypergeometric(pool,k,size=4096)
 nz=(x>0).sum(axis=1);r=k//2
 retain=np.ones(k+1);retain[0]=0.
 for a in range(1,r+1):retain[a]=1-math.comb(r,a)/math.comb(k,a)
 return (float(1-singleton/k),float(np.mean(1-x.max(axis=1)/k)),float(np.mean(retain[x].sum(axis=1)/nz)))
def selftest():
 assert np.allclose(metrics([4,0]),[1,0,1])
 assert np.allclose(metrics([1,1]),[0,.5,.5])
 assert np.allclose(metrics([2,2]),[1,.5,5/6])
 assert np.allclose(metrics([1,0]),[0,0,1])
 pool=(2,2,1);v=np.repeat(np.arange(3),pool)
 for k in [1,2,3,5]:
  a=np.array([metrics(np.bincount(v[list(c)],minlength=3)) for c in itertools.combinations(range(5),k)]).mean(axis=0)
  b=np.array(expected(pool,k));assert abs(a[0]-b[0])<1e-10 and np.max(abs(a-b))<.025,(a,b)
if __name__=='__main__':selftest()
