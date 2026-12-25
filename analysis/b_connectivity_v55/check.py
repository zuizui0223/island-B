from pathlib import Path
import hashlib,json
import pandas as pd,numpy as np
p=Path(__file__).parent
for line in (p/'SHA256SUMS').read_text().splitlines():
 h,n=line.split();assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
s=pd.read_csv(p/'results/SUPPORT.csv');r=pd.read_csv(p/'results/RESULTS.csv');d=json.loads((p/'results/DECISION.json').read_text())
assert d['eligible']==491 and d['area_gate']=='failed_v54' and not d['tropical_tested']
assert set(s['mode'])=={'species30','equal_k','breadth_spread'} and s.islands.le(491).all()
assert s.support.eq((s.islands>=100)&(s[['blocks','sources']].min(axis=1)>=20)).all()
assert s.loc[s['mode']=='breadth_spread','max_spread_delta'].le(.05+1e-10).all()
assert d['validity_gate']==(d['valid_islands']>=.85*491)
for name,g in r.groupby('mode'):
 q=g.set_index('metric').estimate
 np.testing.assert_allclose(q.iso,q.island_iso-q.donor_iso,atol=1e-9)
 np.testing.assert_allclose(q.giant,q.donor_giant-q.island_giant,atol=1e-9)
 assert g.lower.le(g.upper).all()
a=r.query("mode=='species30' and metric in ['iso','giant']");b=r.query("mode=='equal_k' and metric in ['iso','giant']");c=r.query("mode=='breadth_spread' and metric in ['iso','giant']")
assert d['primary_pass']==bool(d['validity_gate'] and (a.estimate>=2).all() and (a.lower>0).all() and (b.estimate>0).all() and (b.upper>0).all() and not bool(s.iloc[0].saturation))
assert d['primary_equiv']==bool(d['validity_gate'] and (a.lower>=-2).all() and (a.upper<=2).all())
assert d['conditional_pass']==bool(s.iloc[2].support and len(c)==2 and (c.estimate>=2).all() and (c.lower>0).all())
print('Topology contrast arithmetic, fixed decisions, coverage support and hashes verified.')
