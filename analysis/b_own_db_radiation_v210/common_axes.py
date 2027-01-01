"""Direct paired cross-trait tests on identical plant pairs, no comparing
coefficients from different coverage. Nonfocal assurance context only."""
import pathlib,sys,json,gzip,itertools
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v208'))
import species_pairs208 as v
O=pathlib.Path('private_inputs/v210_owner');q=pd.read_csv(O/'macro_carrier.csv.gz',low_memory=False)
r=json.load(gzip.open(O/'macro_results.json.gz','rt'));res=r['results'];mom=r['moments'];sup=r['support']
ax=['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class']
for gate in ['standard','minimal']:
 for origin in ['all','oceanic','continental']:
  w=q[q['context_'+gate]]
  if origin!='all':w=w[w.origin.eq(origin)]
  for geo in ['within','between','both']:
   x=w if geo=='both' else w[w.between.eq(int(geo=='between'))]
   for a,b in itertools.combinations(ax,2):
    ys=[a,b,'climate_res'];base=['fd','pool_log_visitors','log_cells','fragment','climate_heterogeneity','outer_gap','nearest_island','af','local_backup']+(['log_distance'] if geo=='between' else ['between','log_distance'] if geo=='both' else [])
    z=x.dropna(subset=ys+base).copy()
    if not len(z):continue
    z['fd_af']=(z.fd-z.fd.mean())*(z.af-z.af.mean())
    z['fd_between']=(z.fd-z.fd.mean())*z.between;z['af_between']=(z.af-z.af.mean())*z.between
    tt=base+['fd_af']+(['fd_between','af_between'] if geo=='both' else [])
    tag=f'common/{gate}/{origin}/{geo}/{a}/{b}';sup[tag]=v.support(z)
    for order in [ys,[b,a,'climate_res']]:
     k=tag+'/'+order[0];m,moments=v.fit_multi(z,order,tt,['fd','af','fd_af','fd_between','af_between']);res[k]=m
     if moments is not None:mom[k]=moments
    if gate=='standard' and geo=='both' and origin=='all':
     print(tag,sup[tag],res[tag+'/'+a]['status'],res[tag+'/'+a].get('coefficients',{}).get('fd_af'),flush=True)
r['common_axes']=True
(O/'macro_results.json.gz').write_bytes(gzip.compress(json.dumps(r,allow_nan=False,separators=(',',':')).encode(),mtime=0))
print('total',len(mom),flush=True)
