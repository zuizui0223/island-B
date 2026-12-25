import json,hashlib
import pandas as pd
from pathlib import Path
p=Path(__file__).parent
for line in (p/'SHA256SUMS').read_text().splitlines():
 h,n=line.split();assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h
d=pd.read_csv(p/'results/DEPTH.csv');s=json.loads((p/'results/DECISION.json').read_text())
assert d.reference_species.tolist()==[2234,4450] and d.coverage_count_eligible.tolist()==[491,332]
assert d.solver_status.eq('infeasible').all() and not d.depth_gate.any() and s['status']=='depth_fail' and not s['graph_outcomes_calculated']
print('Both constrained depth gates infeasible; no graph outcomes.')
