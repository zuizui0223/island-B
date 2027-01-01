"""Matched-genus-within-archipelago comparison; contrast within and between
pairs while keeping study eligibility, observed endpoints and response scale fixed."""
import pathlib,sys,json,gzip
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v208'))
from species_pairs208 import fit_multi,support
P=pathlib.Path('private_inputs/v209_owner')
r=json.load(gzip.open(P/'results.json.gz','rt'))
for m in [1,2,3]:
 q=pd.read_csv(P/f'pairs_m{m}.csv.gz');q=q[~q.conspecific]
 for mode in ['named','expanded']:
  y='guild_'+mode;d='degree_'+mode
  for geo,controls in [('base',[]),('geo',['fragment','climate_heterogeneity','outer_gap','nearest_island']),('assurance',['af','local_backup'])]:
   tt=['fd','between','fd_between','log_distance','pool_log_visitors',d,'log_cells']+controls
   z=q.dropna(subset=[y,'climate_res']+tt).copy()
   # Same archipelago and same genus must contain both comparison categories.
   z=z[z.groupby(['block','genus']).between.transform('nunique').eq(2)].copy()
   tag=f'm{m}/all/{mode}/distinct/matched_geo/{geo}'
   r['support'][tag]=support(z)
   z['genus']=z.genus+'@'+z.block
   a,b=fit_multi(z,[y,'climate_res'],tt,['fd','between','fd_between','af','local_backup'],within=True)
   r['results'][tag]=a
   if b is not None:r['moments'][tag]=b
   print(tag,r['support'][tag],a['status'],a.get('coefficients',{}).get('fd_between'))
(P/'results.json.gz').write_bytes(gzip.compress(json.dumps(r,allow_nan=False,separators=(',',':')).encode(),mtime=0))
