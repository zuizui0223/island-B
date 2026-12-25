"""Aggregate status coverage in native analysis sample, no island-level outputs."""
from pathlib import Path
import argparse
import pandas as pd
from types import SimpleNamespace
import sys, types
try:
    import statsmodels.api
except ImportError:
    sys.modules['statsmodels']=types.ModuleType('statsmodels')
    sys.modules['statsmodels.api']=types.ModuleType('statsmodels.api')
    sys.modules['statsmodels'].api=sys.modules['statsmodels.api']
import run
p=argparse.ArgumentParser()
for x in ['occurrence','symmetry','geography','islands','status','output']: p.add_argument('--'+x,type=Path,required=True)
a=p.parse_args(); a.status_column='origin_status'
o,geo=run.load(a); d=geo.join(run.shares(o),how='inner')
s=pd.read_csv(a.status,usecols=['island_id','accepted_species','origin_status']).drop_duplicates()
counts=pd.crosstab(s.island_id,s.origin_status)
counts['total']=counts.sum(axis=1); counts['known_fraction']=(counts.native+counts.introduced)/counts.total
rows=[]
for cutoff in [30,100]:
    f=d[(d.n_scored>=cutoff)&(d.area_km2>0)&d.distance_to_continent_km.ge(0)].dropna(subset=run.PCS).join(counts)
    f['quartile']=pd.qcut(f.distance_to_continent_km.rank(method='first'),4,labels=False)+1
    for q,g in f.groupby('quartile'):
        rows.append(dict(min_species=cutoff,quartile=int(q),islands=len(g),native_records=int(g.native.sum()),introduced_records=int(g.introduced.sum()),unresolved_records=int(g.unresolved.sum()),mean_known_fraction=g.known_fraction.mean(),median_known_fraction=g.known_fraction.median()))
pd.DataFrame(rows).to_csv(a.output,index=False)
