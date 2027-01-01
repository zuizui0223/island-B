"""Leave-one-archipelago descriptive sensitivity for two directly paired axis
comparisons; exploratory, not an independent confirmatory hypothesis test."""
import pathlib,sys,json,gzip
import pandas as pd
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v208'))
import species_pairs208 as v
O=pathlib.Path('private_inputs/v210_owner');q=pd.read_csv(O/'macro_carrier.csv.gz',low_memory=False);q=q[q.context_standard]
r=json.load(gzip.open(O/'macro_results.json.gz','rt'));summary={}
axes=[('db12_flower_primary_color','db12_floral_symmetry'),('db12_tube_depth_class','db12_flower_size_class'),('db12_flower_primary_color','db12_tube_depth_class')]
for a,b in axes:
 base=['fd','pool_log_visitors','log_cells','fragment','climate_heterogeneity','outer_gap','nearest_island','af','local_backup','between','log_distance'];ys=[a,b,'climate_res']
 w=q.dropna(subset=ys+base).copy();out=[]
 for block in sorted(w.block.unique()):
  z=w[w.block.ne(block)].copy();z['fd_af']=(z.fd-z.fd.mean())*(z.af-z.af.mean());z['fd_between']=(z.fd-z.fd.mean())*z.between;z['af_between']=(z.af-z.af.mean())*z.between;tt=base+['fd_af','fd_between','af_between']
  m,mo=v.fit_multi(z,ys,tt,['fd_af']);tag=f'leaveout/{a}/{b}/{block}';r['results'][tag]=m;r['support'][tag]=v.support(z)
  if mo is not None:r['moments'][tag]=mo;out.append((block,m['coefficients']['fd_af']))
 summary[a+'/'+b]={}
 for y in [a,b,'climate_res',a+'_minus_'+b,a+'_minus_climate_res']:
  x=[z[y]['beta'] for _,z in out];summary[a+'/'+b][y]=dict(n=len(x),min=min(x),max=max(x),positive=sum(t>0 for t in x),negative=sum(t<0 for t in x))
 print(a,b,summary[a+'/'+b],flush=True)
r['leaveout']=summary
(O/'macro_results.json.gz').write_bytes(gzip.compress(json.dumps(r,allow_nan=False,separators=(',',':')).encode(),mtime=0));print(len(r['moments']))
