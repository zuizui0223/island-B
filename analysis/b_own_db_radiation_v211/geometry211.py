"""Matched island-genus analysis, independent of floral coverage.
Available climate width from actual raster variance on global centroid scales.
Alternative DEM fragmentation thresholds, common support, island age, leaveout.
No causal or rate interpretation of the conditional extant endemic count."""
import pathlib,sys,gzip,json,zipfile
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v208'))
import species_pairs208 as v
P=v.P;O=P/'v211_owner'
q=pd.read_csv(O/'macro_context_updated.csv.gz',low_memory=False)
geo=pd.read_csv(P/'v207_owner/origin_crosswalk.csv').set_index('island_id')
r=pd.read_csv(P/'island_raster_metrics_v1461.csv.gz').set_index('island_id')
with zipfile.ZipFile(P/'v157_centroid_sealed.zip') as z:
 a=next(x for x in json.loads(z.read('centroid_receipt.json'))['panels'] if x['name']=='climate' and x['unc']==500)
V=sum(r[e.replace('clim','bio')+'_var']/a['sd'][e]**2 for e in a['env'])
q=q[q.context_standard&q.between.eq(0)&~q.conspecific].copy()
q['climate_relative']=np.log1p(np.expm1(q.climate_res)/q.i.map(V).where(lambda x:x>1e-10))
# Retain exactly the same complete measured species groups as the pre-expansion
# v211 lineage analysis. Context terms refreshed on that group.
old=pd.read_csv(O/'lineage_carrier.csv.gz',low_memory=False);old=old[old.gate.eq('standard')&old.axis.eq('climate_res')&old.scope.eq('native')].copy()
assert not old.duplicated(['island_id','genus']).any()
gg=q.groupby(['i','genus']).agg(climate_relative=('climate_relative','mean'),relative_observed=('climate_relative','count'),n_pairs=('climate_res','count'),**{k:(k,'mean') for k in ['fd','local_backup','pool_log_visitors','pool_classified','pool_coverage']}).reset_index().rename(columns={'i':'island_id'})
gg.loc[gg.relative_observed.ne(gg.n_pairs),'climate_relative']=np.nan
for k in ['fd','local_backup','pool_log_visitors','pool_classified','pool_coverage']:old=old.drop(columns=k)
z=old.merge(gg,on=['island_id','genus'],validate='one_to_one');assert (z.n_pairs==z.measured_n*(z.measured_n-1)//2).all()
for t in ['frag250','frag500','frag250_4','mask_area_fraction','dem_polygon_fraction','climate_polygon_fraction']:z[t]=z.island_id.map(r[t])
z['climate_width']=np.log1p(z.island_id.map(V));assert np.allclose(z.fragment,z.frag250)
z['fd_af']=(z.fd-z.fd.mean())*(z.af-z.af.mean())
results={};mom={};support={}
def fit(tag,w,ys,terms,focus):
 w=w.dropna(subset=ys+terms);a,b=v.fit_multi(w,ys,terms,focus);results[tag]=a
 support[tag]=dict(units=len(w),islands=w.island_id.nunique(),archipelagos=w.block.nunique(),species_incidence=int(w.measured_n.sum()),endemic_incidence=int(w.strict_n.sum()))
 if b is not None:mom[tag]=b
for origin in ['all','oceanic','oceanic_volcanic','continental']:
 w=z if origin=='all' else z[z.origin.eq('oceanic')&z.volcanic] if origin=='oceanic_volcanic' else z[z.origin.eq(origin)]
 for count in ['log_strict','log_endemic','log_n']:
  x=['fd','pool_log_visitors','log_cells','area','climate_heterogeneity','outer_gap','nearest_island']+(['log_n'] if count!='log_n' else [])
  if origin=='all':
   w=w.copy();w['oceanic']=w.origin.eq('oceanic').astype(float);w['fd_oceanic']=(w.fd-w.fd.mean())*w.oceanic;x+=['oceanic','fd_oceanic']
  for norm in ['climate_res','climate_relative']:
   ys=[count,norm]
   tag=f'{origin}/{count}/{norm}'
   # Alternative threshold tests all on the exact same complete cases.
   a=w.dropna(subset=ys+x+['frag250','frag500','frag250_4']).copy()
   for fr in ['frag250','frag500','frag250_4']:
    focus=['fd','fd_oceanic',fr,'climate_heterogeneity','outer_gap','nearest_island','fd_af']
    fit(tag+'/'+fr,a,ys,x+[fr],focus)
    if fr=='frag250':
     for extra in ['age','relief','af']:
      tt=x+[fr]+(['af','local_backup','fd_af'] if extra=='af' else [extra])
      b=a.dropna(subset=ys+tt);fit(tag+'/'+extra,b,ys,tt,focus);fit(tag+'/'+extra+'_common_base',b,ys,x+[fr],focus)
     if origin in ['oceanic','oceanic_volcanic'] and count=='log_strict':
      for block in sorted(a.block.unique()):fit(tag+'/leaveout/'+str(block),a[a.block.ne(block)],ys,x+[fr],focus)
z.to_csv(O/'geometry_carrier.csv.gz',index=False)
s=dict(results=results,moments=mom,support=support,availability_formula='log1p(squared centroid distance / sum of four within-island raster variances on global v157 500m scaling)',fixed_groups=len(old),matched_updated_groups=len(z))
(O/'geometry_results.json.gz').write_bytes(gzip.compress(json.dumps(s,allow_nan=False,separators=(',',':')).encode(),mtime=0))
print('geometry',len(mom),'fits',len(results),'attempts',flush=True)
for k,m in results.items():
 if k in ['oceanic/log_strict/climate_res/frag250','oceanic/log_strict/climate_relative/frag250','oceanic_volcanic/log_strict/climate_relative/frag250','oceanic/log_strict/climate_res/frag500','oceanic/log_strict/climate_res/frag250_4']:
  print(k,support[k],{x:y for x,y in m.get('coefficients',{}).items() if x in ['frag250','frag500','frag250_4','climate_heterogeneity','fd']},flush=True)
