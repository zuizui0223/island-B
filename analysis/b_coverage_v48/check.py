from pathlib import Path
import hashlib
import pandas as pd,numpy as np
p=Path(__file__).parent
for n,h in {'COVERAGE':'003a6bea791fe31370094babca4c79f06d6189d60b28f9ea9f75a1091f3a011c','SLOPES':'45a8e16f78c87a34b1d50f4e5c2a84e1564e7b88fd8c56f5bd886304b1a3c994','SUBSETS':'560169e92fbed3b286cfcf3605fac415bb9e5ba9e285ec94def3b4aff5a16ea7'}.items():
 assert hashlib.sha256((p/(n+'.csv')).read_bytes()).hexdigest()==h
a=pd.read_csv(p/'SUBSETS.csv').set_index('subset')
assert len(a)==9 and a.loc['all','n']==106
np.testing.assert_allclose(a.observed-a.null,a.residual,atol=1e-10)
np.testing.assert_allclose(a.loc['all','residual'],4.4776588,atol=1e-6)
np.testing.assert_allclose((a.loc['primary_joint_high','residual']*28+a.loc['primary_complement','residual']*78)/106,a.loc['all','residual'],atol=1e-10)
r=a.loc['primary_joint_high']
assert r.n==28 and r.blocks==10 and r.sources==8
assert not (r.n>=30 and r.blocks>=10 and r.sources>=10 and r.lower>0)
assert not (r.lower>=-2 and r.upper<=2)
assert all(a.loc[k,'lower']>0 for k in ['trait_high','documentation_high','donor_high','roster_high'])
print('PASS: v48 aggregate verified; primary documentation gate inconclusive, stage 2 not opened.')
