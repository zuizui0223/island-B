"""Small enumerated tests of null expectations and exact mass conservation."""
import sys,itertools
from pathlib import Path
import numpy as np
from scipy.stats import hypergeom
from scipy.optimize import linprog
# Standalone CI tests do not need owner DB. Import definitions only via AST.
import ast
H=Path(__file__).resolve().parent
from functools import lru_cache
def definitions(path,names,ns):
 root=ast.parse(path.read_text());nodes=[n for n in root.body if isinstance(n,ast.FunctionDef) and n.name in names]
 exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),'exec'),ns)
ns={'np':np,'hypergeom':hypergeom,'lru_cache':lru_cache,'G':['x','y','z'],'GC':{'x':0,'y':1,'z':2}}
definitions(H/'model226.py',{'backup','null_backup','null_min','decompose'},ns)
definitions(H/'morph226.py',{'matchmass'},ns)
a={'a':('x',1),'b':('x',1)};b={'a':('x',1),'c':('x',1)}
assert np.allclose(ns['decompose'](a,b),(.5,0,.5))
b={'a':('x',1),'c':('y',1)}
assert np.allclose(ns['decompose'](a,b),(.5,.5,0))
c=(3,2,1);labs=np.repeat(range(3),c)
for d in [2,3,4]:
 vals=[]
 for k in itertools.combinations(range(6),d):vals.append(ns['backup'](np.bincount(labs[list(k)],minlength=3)))
 assert np.isclose(np.mean(vals),ns['null_backup'](c,d))
 vals=[]
 for k in itertools.combinations(range(6),d):
  for j in itertools.combinations(range(6),2):
   vals.append(np.minimum(np.bincount(labs[list(k)],minlength=3)/d,np.bincount(labs[list(j)],minlength=3)/2).sum())
 assert np.isclose(np.mean(vals),ns['null_min'](c,d,c,2))
rng=np.random.default_rng(226)
for i in range(50):
 x=rng.normal(size=4);y=rng.normal(size=5);w=rng.dirichlet(np.ones(4));z=rng.dirichlet(np.ones(5));h=.4
 A=np.zeros((9,20))
 for a,b in itertools.product(range(4),range(5)):A[a,5*a+b]=1;A[4+b,5*a+b]=1
 bounds=[(0,None if abs(a-b)<=h else 0) for a,b in itertools.product(x,y)]
 r=linprog(-np.ones(20),A_ub=A,b_ub=np.r_[w,z],bounds=bounds,method='highs')
 assert r.success and np.isclose(-r.fun,ns['matchmass'](x,y,w,z,h))
print('TV conservation, enumerated finite-pool nulls, and 50 exact LP matching checks passed.')
