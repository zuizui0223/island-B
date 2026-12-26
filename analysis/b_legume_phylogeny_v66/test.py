import io
import numpy as np,pandas as pd
from Bio import Phylo
from run import match_tree,covariance,pgls,design
tree=Phylo.read(io.StringIO('((PAPILIONOIDEAE_A_a_X:1,PAPILIONOIDEAE_A_b_X:1):2,(CAESALPINIOIDEAE_B_c_X:2,CAESALPINIOIDEAE_B_d_X:2):1);'),'newick')
s=pd.DataFrame({'acc':['A a','A b','B c','B d'],'accepted_species':['A a','A b','B c','B d']})
m=match_tree(tree,s);C=covariance(tree,m,list(s.acc))
np.testing.assert_allclose(C,[[1,2/3,0,0],[2/3,1,0,0],[0,0,1,1/3],[0,0,1/3,1]])
y=np.array([0.,1.,3.,2.]);X=design([0,0,1,1])
r=pgls(y,X,C,0);np.testing.assert_allclose(r['b'],np.linalg.lstsq(X,y,rcond=None)[0])
print('Tree covariance and OLS equivalence pass')
