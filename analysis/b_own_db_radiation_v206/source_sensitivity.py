"""Remove largest providers and split independent citation identifiers;
never treat a missing interaction as absent or a source split as a new
experimental replication. Rebuild all nonfocal predictors consistently.
Fixed v205 macro responses and exact shared eligibility."""
import pathlib,sys,json,gzip,hashlib
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v205'))
from macro import P,load,sel,eligible,DEMO,GEO,RAW,RED,F,B,pool_context,portfolio,context,K
from fit_weighted import fit
O=P/'v206_owner';O.mkdir(exist_ok=True)
Y=DEMO+['climate_log']
def main():
 z=pd.read_csv(P/'v205_owner/macro_carrier.csv.gz',low_memory=False)
 n,l,reg=load();assert len(l)==20353
 # Provider labels are hashed in private carrier. Remove top 3 by unique
 # positive island/plant/visitor edge count; no choice by coefficients.
 sizes=l.groupby('provider').size().sort_values(ascending=False)
 sets={f'omit_provider_{i+1}':l[l.provider.ne(k)] for i,k in enumerate(sizes.head(3).index)}
 # Deterministic independent reference split; the same source study stays
 # within one half. No sampling IID within islands asserted.
 def h(x):return int(hashlib.sha256(str(x).encode()).hexdigest()[:8],16)%2
 split=l.study.map(h)
 sets.update({'reference_half_0':l[split.eq(0)],'reference_half_1':l[split.eq(1)]})
 rr={};mm={};support={};receipt={'source_edges':len(l),'providers':int(sizes.size),'largest_provider_edges':list(map(int,sizes.head(3))),'splits':{}}
 for k,w in sets.items():
  c=pool_context(n,w,reg);a=context(n,portfolio(w,reg),3,2)
  base=z[z.panel.isin(['climate','dated','full'])].copy()
  # Preserve all old exposure/effort fields used in the reference fit.
  keep=[F,B,'plants','genera','visitors','links','pool_classified','local_nprofiles','local_ngenera','strict_portfolio','equalgenus_fd']+RAW
  keep=list(dict.fromkeys(keep))
  for v in keep:base['ref_'+v]=base[v]
  replaces=(set(c.columns)|set(a.columns))-set(K)
  b=base.drop(columns=[v for v in replaces if v in base]).merge(c,on=K,how='left',validate='many_to_one').merge(a,on=K,how='left',validate='many_to_one')
  b['pool_fd']=1-b.pool_simp;b['equalgenus_fd']=1-b.pool_equal_simp
  b['strict_portfolio']=b.local_nprofiles.ge(np.log1p(10)-1e-9)&b.local_ngenera.ge(np.log1p(5)-1e-9)
  receipt['splits'][k]={'edges':len(w),'islands':w.island_id.nunique(),'study_ids':w.study.nunique()}
  for lev in ['moderate','strict']:
   for panel in ['climate','dated','full']:
    v=sel(b[b.panel.eq(panel)],lev)
    minp,ming,minv,minl=(10,5,10,20) if lev=='strict' else (5,3,8,10)
    v=v[v.ref_plants.ge(minp)&v.ref_genera.ge(ming)&v.ref_visitors.ge(minv)&v.ref_links.ge(minl)&v.ref_pool_classified.ge(.5)]
    if lev=='strict':v=v[v.ref_strict_portfolio]
    y=DEMO+([] if panel=='full' else ['climate_log'])+(['split_density','BM','OU'] if panel=='dated' else [])
    G=GEO+RAW+([] if panel=='full' else ['mean_cells']);R=RED+([] if panel=='full' else ['mean_cells'])
    oldG=['ref_'+c if 'ref_'+c in v.columns else c for c in G]
    v=eligible(v,y,G+oldG+[F,B,'ref_'+F,'ref_'+B])
    key=f'{k}/{lev}/{panel}';support[key]={'rows':len(v),'islands':v.island_id.nunique(),'blocks':v.block.nunique(),'genera':v.genus.nunique(),'fd_correlation':float(v[F].corr(v['ref_'+F])) if len(v)>2 and v[F].std()>0 and v['ref_'+F].std()>0 else None}
    for spec,controls in [('full',G),('reduced',R)]:
     old=['ref_'+c if 'ref_'+c in v.columns else c for c in controls]
     # Exact same carrier, fit both entire and reduced network context.
     for lab,c,x in [('ref',old,['ref_'+F,'ref_'+B]),('subset',controls,[F,B])]:
      tag=f'{key}/{spec}/{lab}';r,m=fit(v,y,c+x,[],x);rr[tag]=r
      if m is not None:mm[tag]=m
  print(k,receipt['splits'][k],flush=True)
 d=dict(receipt=receipt,support=support,results=rr,moments=mm)
 (O/'source_results.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('source fits',len(mm),'attempts',len(rr),flush=True)
 for k,v in rr.items():
  if v['status']=='fit' and '/climate/full/' in k:
   f=F if k.endswith('/subset') else 'ref_'+F;print(k,v['support'],v['coefficients'][f]['endemic_log_minus_climate_log'],flush=True)
if __name__=='__main__':main()
