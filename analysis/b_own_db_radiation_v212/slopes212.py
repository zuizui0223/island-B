"""Interpret interaction with observed lower/upper quartiles of nonfocal measured
categorical autonomy. Sensitivity to removal of archipelagos and quantitative
AF on the same outcome carrier. Weighted standardized marginal slopes, not
causal experimental effects. Sufficient moments are independently replayable."""
import pathlib,sys,json,gzip
import numpy as np,pandas as pd
from scipy.stats import t
H=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v208'))
import species_pairs208 as v
P=v.P;O=P/'v212_owner'
b=pd.read_csv(O/'fixed_climate_assurance.csv.gz',low_memory=False)
a=pd.read_csv(P/'v211_owner/lineage_carrier.csv.gz',low_memory=False);a=a[a.gate.eq('standard')&a.scope.eq('native')&a.axis.eq('db12_floral_symmetry')].copy()
ks=['fd','pool_log_visitors','original_auto5','candidate_auto5','combined_bag_cross5','expanded_bag_cross5','raz_bag_cross5']
a=a.drop(columns=[k for k in ks if k in a]).merge(b[['island_id','genus']+ks],on=['island_id','genus'],validate='many_to_one')
results={};mom={};support={};slopes={}
def fit(key,w,ys,tt):
 r,m=v.fit_multi(w,ys,tt,['fd','assurance','fd_assurance','fragment','frag_assurance']);results[key]=r
 support[key]=dict(units=len(w),islands=w.island_id.nunique(),blocks=w.block.nunique(),strict_incidence=int(w.strict_n.sum()),measured_incidence=int(w.measured_n.sum()))
 if not m:return
 mom[key]=m
 wt=1/w.groupby('island_id').island_id.transform('size').to_numpy();wt/=wt.sum()
 def sd(col):
  x=w[col].to_numpy();return np.sqrt(np.average((x-np.average(x,weights=wt))**2,weights=wt))
 A=w.assurance.to_numpy();sidx=np.argsort(A);sortA=A[sidx];cs=np.cumsum(wt[sidx]);qs=[float(sortA[np.searchsorted(cs,k)]) for k in [.25,.75]]
 def slope(f,c):
  x=np.ones(len(m['terms']))*0;x[m['terms'].index(f)]=1
  inter='fd_assurance' if f=='fd' else 'frag_assurance'
  x[m['terms'].index(inter)]=(c-A.mean())*sd(f)/sd(inter)
  X=np.array(m['xx']);iv=np.linalg.inv(X);B=iv@np.array(m['xy'])
  out={}
  for j,y in enumerate(m['outcomes']):
   p=float(x@B[:,j]);r={'beta':p}
   for cl,H0 in m['meat'].items():
    G=m['clusters'][cl];se=np.sqrt(max(0,x@iv@np.array(H0[j])@iv@x*G/(G-1)));ci=t.ppf(.975,G-1)*se;r[cl]=[float(p-ci),float(p+ci)]
   out[y]=r
  return dict(contrast=x.tolist(),coefficients=out)
 slopes[key]=dict(quartiles=qs,slopes={f:{str(q):slope(f,q) for q in qs} for f in ['fd','fragment']})
for panel,w,ys in [('symmetry',a,['log_strict','db12_floral_symmetry','climate_res']),('relative_climate',b,['log_strict','climate_relative']),('absolute_climate',b,['log_strict','climate_res'])]:
 w=w[w.origin.eq('oceanic')].copy();tt=['log_n','fd','pool_log_visitors','log_cells','area','fragment','climate_heterogeneity','outer_gap','nearest_island']
 for k in ['original_auto5','candidate_auto5','expanded_bag_cross5','raz_bag_cross5']:
  q=w.dropna(subset=ys+tt+[k]).copy()
  for leave in ['all']+sorted(q.block.unique()):
   z=q.copy() if leave=='all' else q[q.block.ne(leave)].copy()
   z['assurance']=z[k];z['fd_assurance']=(z.fd-z.fd.mean())*(z.assurance-z.assurance.mean());z['frag_assurance']=(z.fragment-z.fragment.mean())*(z.assurance-z.assurance.mean())
   fit(panel+'/'+k+'/'+leave,z,ys,tt+['assurance','fd_assurance','frag_assurance'])
out=dict(results=results,moments=mom,support=support,slopes=slopes)
(O/'slopes_results.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':')).encode(),mtime=0))
print('slope fits',len(mom),flush=True)
