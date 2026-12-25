"""CI verifies published summary, not original protected biological inputs."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
p=root/'AGGREGATE.csv'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='798c25cd685f52c5bff3817b342418d6b70e6c519963bb7f5cf99b0d7b68ebdd'
d=pd.read_csv(p)
assert len(d)==144 and not d.duplicated(['region','metric','term']).any()
assert list(d)==['region','metric','term','islands','blocks','sources','estimate','lower','upper']
assert (d.lower<=d.estimate).all() and (d.estimate<=d.upper).all()
v=d[d.term=='mean'].pivot(index='region',columns='metric',values='estimate')
for reg,expected in {'northern_midlatitude':[18.97334741794134,18.986427120885036,.2726531553636433],'tropical':[29.15478675547901,24.734456157229918,-.140368742552126]}.items():
    np.testing.assert_allclose(v.loc[reg,['observed_diff','uniform_diff','fixed_residual_diff']],expected,atol=1e-8,rtol=0)
for reg in v.index:
    r=v.loc[reg]
    np.testing.assert_allclose(r.identity_null_diff-r.uniform_diff,r.identity_increment_diff,atol=1e-10)
    np.testing.assert_allclose(r.observed_diff-r.identity_null_diff,r.identity_residual_diff,atol=1e-10)
    np.testing.assert_allclose(r.observed_diff-r.uniform_diff,r.uniform_residual_diff,atol=1e-10)
assert abs(v.loc['tropical','seed_difference_diff'])<.1
assert abs(v.loc['northern_midlatitude','seed_difference_diff'])<.1
assert d.query("region=='tropical' and metric=='identity_residual_diff' and term=='mean'").lower.iloc[0]>2
assert len(d.query("term=='interaction'"))==2
print('PASS: regional aggregate checks, baseline match, algebra, Monte Carlo stability, stage-1 decision. Protected original data was not accessed by CI.')
