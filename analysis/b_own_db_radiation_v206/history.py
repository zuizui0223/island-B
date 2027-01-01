"""Historical mainland connectivity vs geographic remoteness and
selection into observed networks. LGM != geological oceanic origin.
Keep B v205 owner outcomes fixed. Standardized paired contrasts and
actual refitting on common carrier; no imputed missing FD/AF outcomes."""
import pathlib,sys,json,gzip
import pandas as pd,numpy as np
from scipy.optimize import minimize
from scipy.special import expit
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v205'))
from macro import P,sel,eligible,DEMO,GEO,RAW,RED,F,B
from fit_weighted import fit
O=P/'v206_owner';O.mkdir(exist_ok=True)
Y=['endemic_log','nonendemic_log','native_log','endemic_odds','climate_log']
def summary(q):return dict(rows=len(q),islands=q.island_id.nunique(),blocks=q.block.nunique(),genera=q.genus.nunique(),incidences=int(q.n_species.sum()),endemic=int(q.endemic_n.sum()))
def main():
 z=pd.read_csv(P/'v205_owner/macro_carrier.csv.gz',low_memory=False)
 h=pd.read_csv(P/'v155_past_matched.csv')
 assert not h.island_id.duplicated().any() and set(h.no_lgm_connection)=={0,1}
 z=z.merge(h,on='island_id',how='left',validate='many_to_one')
 z['lgm_disconnected']=z.no_lgm_connection
 z['log_dist']=np.log1p(z.distance_to_continent_km)
 z.to_csv(O/'history_carrier.csv.gz',index=False)
 rr={};mm={};ss={};deletions={};diagnostics={}
 def add(k,w,y,t,inter,focus,weight=None,delete=False):
  q=eligible(w,y,t+[weight] if weight else t);r,m=fit(q,y,t,inter,focus,weight_col=weight);rr[k]=r
  if m is not None:mm[k]=m
  if delete and m is not None:
   out={}
   for block in q.block.unique():
    s,_=fit(q[q.block.ne(block)],y,t,inter,focus,weight_col=weight)
    if s['status']!='fit':continue
    for f in focus:
     for y0,c in s['coefficients'].get(f,{}).items():out.setdefault(f+'|'+y0,[]).append(c['beta'])
   deletions[k]={a:dict(fits=len(v),positive=sum(i>0 for i in v),negative=sum(i<0 for i in v),minimum=min(v),maximum=max(v)) for a,v in out.items()}
 # History is a comparative moderator, not a geological reconstruction.
 # Fit the two histories on common FD support and common repeated genus
 # where feasible (no species/carrier switches across outcomes).
 for lev in ['moderate','strict']:
  for panel in ['climate','dated','full']:
   p=z[z.panel.eq(panel)];w=sel(p,lev)
   y=Y if panel=='climate' else (Y+['split_density','BM','OU'] if panel=='dated' else Y[:-1])
   G=GEO+RAW+([] if panel=='full' else ['mean_cells']);R=RED+([] if panel=='full' else ['mean_cells'])
   w=eligible(w,y,G+[F,B,'lgm_disconnected']);tag=f'{lev}/{panel}'
   if not len(w):continue
   l=w[w.lgm_disconnected.eq(0)];r=w[w.lgm_disconnected.eq(1)]
   ss[tag]={'connected':summary(l),'disconnected':summary(r)}
   # Exact overlapping FD exposure (unweighted quantiles on island medians,
   # avoids counting many genera on the same island as more evidence).
   a=l.groupby('island_id')[F].median();b=r.groupby('island_id')[F].median()
   L=max(a.quantile(.1),b.quantile(.1));U=min(a.quantile(.9),b.quantile(.9))
   ss[tag]['overlap']=[float(L),float(U)]
   # Do not change outcome scales after stratification when testing interaction:
   # joint model on all rows provides meaningful standardized effect contrast.
   shared=set(l.genus)&set(r.genus)
   for lab,q in [('all',w),('common_genus',w[w.genus.isin(shared)]),('overlap',w[w[F].between(L,U)])]:
    if not len(q):continue
    for ctag,c in [('full',G),('reduced',R)]:
     x=c+[F,B,'lgm_disconnected'];focus=[F,B,'lgm_disconnected',F+':lgm_disconnected',B+':lgm_disconnected']
     add(f'{tag}/{lab}/{ctag}/interaction',q,y,x,[(F,'lgm_disconnected'),(B,'lgm_disconnected')],focus,delete=(panel=='climate' and lab=='all' and ctag=='full'))
     if panel!='full':
      yy=[v for v in y if v!='native_log']
      add(f'{tag}/{lab}/{ctag}/size',q,yy,x+['log_n'],[(F,'lgm_disconnected'),(B,'lgm_disconnected')],focus)
     # Formal crossed AF x fragment x history with all lower order terms.
     # High dimensional; separate from primary history x FD.
     if panel=='climate' and lab!='common_genus':
      qq=eligible(q,y,x+['expanded_af','expanded_af_n'])
      term=x+['expanded_af','expanded_af_n']
      interactions=[(F,B),(F,'expanded_af'),('expanded_af','fragment'),('expanded_af','lgm_disconnected'),('fragment','lgm_disconnected'),('expanded_af','fragment','lgm_disconnected')]
      focus2=[F,'expanded_af','expanded_af:fragment','expanded_af:fragment:lgm_disconnected']
      add(f'{tag}/{lab}/{ctag}/assurance_history',qq,y,term,interactions,focus2)
   for lab,q in [('connected',l),('disconnected',r)]:
    for ctag,c in [('full',G),('reduced',R)]:
     add(f'{tag}/{lab}/{ctag}/joint',q,y,c+[F,B],[],[F,B,'outer_gap','fragment','climate_heterogeneity'])
     if panel=='climate':
      add(f'{tag}/{lab}/{ctag}/assurance',q,y,c+[F,B,'expanded_af','expanded_af_n'],[(F,B),(F,'expanded_af'),('expanded_af','fragment')],[F,B,'expanded_af:fragment',F+':expanded_af'])
 # Probabilities of satisfying recorded visiting-network eligibility among
 # the 119 islands with the fixed climate-outcome carrier (not all 425).
 # Calibrate observed-island weights using only geography, sampling coverage,
 # effort and native roster size; no endemism or niche responses as input.
 base=z[z.panel.eq('climate')].copy();target=base.groupby('island_id').agg(area=('area','first'),outer_gap=('outer_gap','first'),nearest=('nearest_island','first'),fragment=('fragment','first'),relief=('relief','first'),heterogeneity=('climate_heterogeneity','first'),latitude=('abs_lat','first'),effort=('effort','first'),number_native=('native_n','sum'),mean_coverage=('coverage','mean'),mean_cells=('mean_cells','mean')).reset_index()
 target['number_native']=np.log1p(target.number_native)
 cov=[a for a in target if a!='island_id']
 target=target.dropna(subset=cov).copy()
 for lev in ['moderate','strict']:
  G=GEO+RAW+['mean_cells'];w=eligible(sel(base,lev),Y,G+[F,B]);w=w[w.groupby('genus').island_id.transform('nunique').ge(2)]
  w=w[w.island_id.isin(target.island_id)]
  q=target.copy();q['observed']=q.island_id.isin(w.island_id).astype(float);X=q[cov].to_numpy(float);Z=(X-X.mean(axis=0))/np.maximum(X.std(axis=0),1e-9);X=np.c_[np.ones(len(q)),Z];y=q.observed.to_numpy()
  for lam in [0.5,2.,10.]:
   def obj(b):
    v=X@b;return np.sum(np.logaddexp(0,v)-y*v)+.5*lam*np.sum(b[1:]**2)
   def grad(b):
    v=X.T@(expit(X@b)-y);v[1:]+=lam*b[1:];return v
   res=minimize(obj,np.zeros(X.shape[1]),jac=grad,method='BFGS',options={'gtol':1e-7})
   q['score']=expit(X@res.x);q['raw_w']=y.mean()/q.score
   a=q[q.observed.eq(1)].copy();b=q[q.observed.eq(0)].copy()
   for cap in [3.,5.,10.]:
    a['ipw']=a.raw_w.clip(upper=cap);ww=a.ipw.to_numpy();before=np.abs(Z[q.observed.eq(1)].mean(axis=0)-Z.mean(axis=0));after=np.abs(np.average(Z[q.observed.eq(1)],axis=0,weights=ww)-Z.mean(axis=0))
    tag=f'{lev}/ipw{lam}/cap{cap}'
    diagnostics[tag]=dict(target_islands=len(q),observed_islands=len(a),missing_islands=len(b),ess=float(ww.sum()**2/(ww@ww)),weight_min=float(ww.min()),weight_max=float(ww.max()),unweighted_mean_abs_smd=float(before.mean()),weighted_mean_abs_smd=float(after.mean()),observed_score_range=[float(a.score.min()),float(a.score.max())],unobserved_score_range=[float(b.score.min()),float(b.score.max())])
    h=w.merge(a[['island_id','ipw']],on='island_id',validate='many_to_one')
    add(tag+'/full',h,Y,G+[F,B],[],[F,B],weight='ipw')
    add(tag+'/reduced',h,Y,RED+['mean_cells',F,B],[],[F,B],weight='ipw')
  # Same target complete cases, conventional equal-island weight.
  add(f'{lev}/ipw_reference',w,Y,G+[F,B],[],[F,B])
 d=dict(results=rr,moments=mm,support=ss,sensitivity=deletions,diagnostics=diagnostics)
 (O/'history_results.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('history',len(mm),len(rr),flush=True)
 for k,v in rr.items():
  if v['status']=='fit' and ('/climate/all/full/interaction' in k or '/climate/connected/full/joint' in k or '/climate/disconnected/full/joint' in k or 'ipw2.0/cap5.0/full' in k or '/climate/disconnected/full/assurance' in k):
   print(k,v['support'],{f:{y:a for y,a in c.items() if y in ['endemic_log','climate_log','endemic_log_minus_climate_log']} for f,c in v['coefficients'].items() if f in [F,F+':lgm_disconnected','expanded_af:fragment']},flush=True)
if __name__=='__main__':main()
