"""Exact species pair date coverage and tree-sister support; independent of group-rate fitting."""
from pathlib import Path
import json
import pandas as pd,numpy as np
from tree221 import Tree
P=Path('private_inputs');O=P/'v221_owner';out={}
for tp in ['GBOTB','GBMB']:
 t=Tree(P/'v221_trees'/f'{tp}.tre')
 for panel,f in [('broad','carrier_broad_updated.csv.gz'),('direct','carrier_expanded.csv.gz')]:
  d=pd.read_csv(P/'v216_owner'/f,low_memory=False);d=d[~d.conspecific].copy();m=d.sa.isin(t.tips)&d.sb.isin(t.tips);w=d[m].copy();w['tree_age'],w['tree_sister']=t.pairage(w.sa,w.sb)
  w=w[w.tree_age.gt(.001)]
  orig=int(d.patristic.notna().sum())
  for ori,z in [('all',w),('oceanic',w[w.origin.eq('oceanic')])]:
   for scale,q in [('within',z[z.between.eq(0)]),('between',z[z.between.eq(1)])]:
    out[f'{tp}/{panel}/{ori}/{scale}']={'prior_dated_pairs_full_carrier':orig,'dated_rows':len(q),'unique_pairs':len({tuple(sorted(i)) for i in zip(q.sa,q.sb)}),'tree_sister_rows':int(q.tree_sister.sum()),'median_age_Ma':float(q.tree_age.median()) if len(q) else None,'archipelagos':q.block.nunique(),'islands':len(set(q.i)|set(q.j)),'joint_climate_flower':int(q[['climate_res','color_symmetry']].notna().all(axis=1).sum()),'strict':int(q.strict.sum())}
 print(tp,'done',flush=True)
(O/'pair_audit.json').write_text(json.dumps(out,indent=2))
