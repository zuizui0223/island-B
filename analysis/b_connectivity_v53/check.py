import json,hashlib
from pathlib import Path
import pandas as pd
p=Path(__file__).parent
for line in (p/'SHA256SUMS').read_text().splitlines():
 h,n=line.split();assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
d=pd.read_csv(p/'results/DEPTH.csv');b=pd.read_csv(p/'results/BALANCE.csv');s=json.loads((p/'results/DECISION.json').read_text())
assert s['graph_outcomes_calculated'] is False and s['three_axis_reference_species']==2234 and s['two_axis_reference_species']==4450
assert d.north_total.eq(742).all() and (d.coverage_count_eligible<=d.count_eligible).all()
g=(d.coverage_count_eligible>=100)&(d[['eligible_blocks','eligible_donors']].min(axis=1)>=20)&(d.small_large_pairs>=30)&(d[['small_blocks','small_donors','large_blocks','large_donors']].min(axis=1)>=10)
assert g.eq(d.depth_gate).all() and b.max_ratio.le(1.25+1e-12).all()
assert s['status']==('depth_pass_'+d.iloc[-1].panel if d.iloc[-1].depth_gate else 'depth_fail')
print('Outcome-blind depth decision, calipers and aggregate hashes verified.')
