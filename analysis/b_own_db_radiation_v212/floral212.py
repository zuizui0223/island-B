"""Sensitivity/extension of matched floral-axis lineage panels; all comparative
endpoints use the same measured species set, not different coverage carriers.
Original source AF and DB conditional AF use separately aligned contexts."""
import pathlib,sys,json,gzip
import numpy as np,pandas as pd
H=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v208'))
import species_pairs208 as v
P=v.P;O=P/'v212_owner'
a=pd.read_csv(P/'v211_owner/lineage_carrier.csv.gz',low_memory=False)
a=a[a.gate.eq('standard')&a.scope.eq('native')&~a.axis.eq('climate_res')].copy()
x=pd.read_csv(O/'fixed_climate_assurance.csv.gz',low_memory=False)
ks=['fd','pool_log_visitors','original_auto5','candidate_auto5','combined_bag_cross5','expanded_bag_cross5','raz_bag_cross5','raz_fruit5','raz_seed5']
a=a.drop(columns=[k for k in ks if k in a]).merge(x[['island_id','genus']+ks],on=['island_id','genus'],validate='many_to_one')
res={};mom={};sup={};coverage={}
def fit(tag,w,ys,tt):
 z=w.dropna(subset=ys+tt);r,b=v.fit_multi(z,ys,tt,['fd','assurance','fd_assurance','fragment','frag_assurance','climate_heterogeneity'])
 res[tag]=r;sup[tag]=dict(units=len(z),islands=z.island_id.nunique(),blocks=z.block.nunique(),strict_incidence=int(z.strict_n.sum()),measured_incidence=int(z.measured_n.sum()))
 if b is not None:mom[tag]=b
for ax,h in a.groupby('axis'):
 for origin in ['all','oceanic','continental']:
  w=h.copy() if origin=='all' else h[h.origin.eq(origin)].copy()
  w['oceanic']=w.origin.eq('oceanic').astype(float)
  for count in ['log_strict','log_endemic']:
   ys=[count,ax,'climate_res'];tt=['log_n','fd','pool_log_visitors','log_cells','area','fragment','climate_heterogeneity','outer_gap','nearest_island']+(['oceanic'] if origin=='all' else [])
   tag=f'{ax}/{origin}/{count}'
   fit(tag+'/base',w,ys,tt)
   for k in ks[2:]:
    q=w.dropna(subset=ys+tt+[k]).copy()
    q['assurance']=q[k];q['fd_assurance']=(q.fd-q.fd.mean())*(q.assurance-q.assurance.mean());q['frag_assurance']=(q.fragment-q.fragment.mean())*(q.assurance-q.assurance.mean())
    fit(tag+'/'+k+'/same_base',q,ys,tt)
    fit(tag+'/'+k+'/dual',q,ys,tt+['assurance','fd_assurance','frag_assurance'])
   if origin=='all':
    q=w.dropna(subset=ys+tt+['combined_bag_cross5','expanded_bag_cross5','raz_bag_cross5','original_auto5']).copy()
    for k in ['combined_bag_cross5','expanded_bag_cross5','raz_bag_cross5','original_auto5']:
     q['assurance']=q[k];q['fd_assurance']=(q.fd-q.fd.mean())*(q.assurance-q.assurance.mean());q['frag_assurance']=(q.fragment-q.fragment.mean())*(q.assurance-q.assurance.mean())
     fit(tag+'/common/'+k,q,ys,tt+['assurance','fd_assurance','frag_assurance'])
(O/'floral_results.json.gz').write_bytes(gzip.compress(json.dumps(dict(results=res,moments=mom,support=sup),allow_nan=False,separators=(',',':')).encode(),mtime=0))
print('floral fit',len(mom),'attempts',len(res),flush=True)
