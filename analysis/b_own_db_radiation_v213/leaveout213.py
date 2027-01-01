"""Leave-one-archipelago assessment of cross-island matched outcomes.
Same-species geographical contrast is a descriptive ecological reference,
not a counterfactual historical ancestor."""
import pathlib,sys,json,gzip
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v209'));import geography209 as g
P=pathlib.Path('private_inputs/v213_owner');v=g.v
q=pd.read_csv(P/'paired.csv.gz',low_memory=False)
a=json.load(gzip.open(P/'results.json.gz','rt'));leave={};refs={}
for m in [1,2,3]:
 y=['new_whole_guild','climate_res'];t=['new_fd','new_pool_log_visitors','new_whole_logdegree','log_distance','log_cells','new_fragment','new_climate_heterogeneity','new_area','new_outer_gap']
 w=q[~q.conspecific&q.new_whole_degree.ge(m)].dropna(subset=y+t)
 for b in sorted(w.block.unique()):
  k=f'leaveout/m{m}/{len(leave)}';x=w[w.block.ne(b)];z,mom=v.fit_multi(x,y,t,['new_fd','new_fragment','new_climate_heterogeneity']);a['results'][k]=z;a['support'][k]=v.support(x)
  if mom is not None:a['moments'][k]=mom
  leave[k]={'omitted_archipelago':b,'status':z['status']}
 for scope,u in [('all',q),('oceanic',q[q.origin.eq('oceanic')])]:
  for tag in ['new_whole','new_bee']:
   y=tag+('_guild' if tag=='new_whole' else '_identity');w=u[u[tag+'_degree'].ge(m)].dropna(subset=[y,'climate_res'])
   z=w.groupby(['island_id','genus','block','conspecific'])[[y,'climate_res']].mean().unstack('conspecific').dropna()
   refs[f'{scope}/m{m}/{tag}']={'units':len(z),'island_pairs':z.index.get_level_values(0).nunique(),'genera':z.index.get_level_values(1).nunique(),'archipelagos':z.index.get_level_values(2).nunique(),'differences':{k:float((z[k][False]-z[k][True]).mean()) for k in [y,'climate_res']} if len(z) else {}}
a['leaveout']=leave;a['geographic_reference']=refs
(P/'results.json.gz').write_bytes(gzip.compress(json.dumps(a,allow_nan=False,separators=(',',':')).encode(),mtime=0))
for m in [1,2,3]:
 z=[a['results'][k]['coefficients'] for k in leave if k.startswith(f'leaveout/m{m}/') and a['results'][k]['status']=='fit'];print(m,len(z),{x:[round(t[x]['new_whole_guild_minus_climate_res']['beta'],3) for t in z] for x in ['new_fd','new_climate_heterogeneity']})
print(refs)
