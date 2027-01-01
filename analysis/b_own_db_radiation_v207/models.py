"""Geological origin x FD on fixed B outcomes, exact joined species sets.
Only published geological labels; excluding ambiguous and group-level matches.
Historical mainland connectivity is a separate moderator, not a proxy for origin.
"""
import pathlib,sys,json,gzip
import pandas as pd,numpy as np
from scipy.stats import t
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v205'))
from macro import P,sel,eligible,DEMO,GEO,RAW,RED,F,B
sys.path.insert(0,str(R/'b_own_db_radiation_v206'))
from fit_weighted import fit
O=P/'v207_owner';O.mkdir(exist_ok=True)
ORIGIN='oceanic';A='expanded_af';RESP=['endemic_log','climate_log','endemic_log_minus_climate_log']
def summary(q):
 return dict(rows=len(q),islands=q.island_id.nunique(),genera=q.genus.nunique(),blocks=q.block.nunique(),species_rows=int(q.n_species.sum()),endemic_rows=int(q.endemic_n.sum()))
def qrepeat(w):
 return w[w.groupby('genus').island_id.transform('nunique').ge(2)].copy()
def slopes(w,m):
 if F not in m['terms'] or F+':'+ORIGIN not in m['terms']:return {}
 q=qrepeat(w);weight=1/q.groupby('island_id').island_id.transform('size'); x=q[ORIGIN].to_numpy();mu=np.average(x,weights=weight);sd=np.sqrt(np.average((x-mu)**2,weights=weight))
 if sd<1e-12:return {}
 iv=np.linalg.inv(np.asarray(m['xx']));beta=np.linalg.solve(m['xx'],m['xy']);out={}
 for label,v in [('continental',0),('oceanic',1)]:
  l=np.zeros(len(m['terms']));l[m['terms'].index(F)]=1;l[m['terms'].index(F+':'+ORIGIN)]=(v-mu)/sd
  a={}
  for y in RESP:
   if y not in m['outcomes']:continue
   j=m['outcomes'].index(y);b=float(l@beta[:,j]);r={'beta':b}
   for scope,H in m['meat'].items():
    G=m['clusters'][scope];se=np.sqrt(max(0,l@iv@np.array(H[j])@iv@l*G/(G-1)));v1=t.ppf(.975,G-1)*se;r[scope]=[b-v1,b+v1]
   a[y]=r
  out[label]=a
 return out
def main():
 z=pd.read_csv(P/'v206_owner/history_carrier.csv.gz',low_memory=False)
 c=pd.read_csv(O/'origin_crosswalk.csv');assert not c.island_id.duplicated().any()
 z=z.merge(c,on='island_id',how='left',validate='many_to_one'); z[ORIGIN]=z.origin.isin(['oceanic']).astype(float);z.loc[z.origin.isna(),ORIGIN]=np.nan
 z.to_csv(O/'origin_carrier.csv.gz',index=False)
 rr={};mm={};ss={};sl={};dels={}
 def add(tag,w,y,c,inter,focus,delete=False):
  q=eligible(w,y,c);r,m=fit(q,y,c,inter,focus);rr[tag]=r
  if m is None:return
  mm[tag]=m
  if (F,ORIGIN) in inter:sl[tag]=slopes(q,m)
  if delete:
   vals={};q=qrepeat(q)
   for b in q.block.unique():
    s,_=fit(q[q.block.ne(b)],y,c,inter,focus)
    if s['status']!='fit':continue
    for f,a in s['coefficients'].items():
     for y0,k in a.items():vals.setdefault(f+'|'+y0,[]).append(k['beta'])
   dels[tag]={k:dict(fits=len(v),positive=sum(x>0 for x in v),negative=sum(x<0 for x in v),minimum=min(v),maximum=max(v)) for k,v in vals.items()}
 for lev in ['moderate','strict']:
  for panel in ['full','climate','dated','color_augmented','form_augmented','symmetry_augmented']:
   y=DEMO+([] if panel=='full' else ['climate_log'])+(['split_density','BM','OU'] if panel=='dated' else [])+(['floral'] if panel.endswith('augmented') else [])
   G=GEO+RAW+([] if panel=='full' else ['mean_cells']);D=RED+([] if panel=='full' else ['mean_cells'])
   allw=eligible(sel(z[z.panel.eq(panel)],lev),y,G+[F,B])
   w=allw.dropna(subset=[ORIGIN]);tag=lev+'/'+panel
   ss[tag]={'all_eligible':summary(qrepeat(allw)),'classified':summary(qrepeat(w)),'origins':{i:summary(qrepeat(q)) for i,q in w.groupby('origin')}}
   if len(w)==0:continue
   a=w[w[ORIGIN].eq(0)];b=w[w[ORIGIN].eq(1)]
   common=set(a.genus)&set(b.genus)
   # Common FD range by island-level medians, not rows.
   x=a.groupby('island_id')[F].median();v=b.groupby('island_id')[F].median()
   L=max(x.quantile(.1),v.quantile(.1));U=min(x.quantile(.9),v.quantile(.9))
   ss[tag]['FD_overlap']=[L,U] if np.isfinite(L+U) else None
   panels=[('classified',w),('common_genus',w[w.genus.isin(common)]),('common_FD',w[w[F].between(L,U)])]
   for lab,q in panels:
    if len(q)==0:continue
    for spec,g in [('full',G),('reduced',D)]:
     term=g+[F,B,ORIGIN];focus=[F,B,ORIGIN,F+':'+ORIGIN,B+':'+ORIGIN]
     add(f'{tag}/{lab}/{spec}/origin',q,y,term,[(F,ORIGIN),(B,ORIGIN)],focus,delete=(panel=='climate' and lab=='classified' and spec=='full'))
     if panel!='full':
      yy=[x for x in y if x!='native_log']
      add(f'{tag}/{lab}/{spec}/size',q,yy,term+['log_n'],[(F,ORIGIN),(B,ORIGIN)],focus)
     if panel=='climate' and lab=='classified':
      # Model geological origin and historical connection simultaneously.
      p=q.dropna(subset=['lgm_disconnected'])
      add(f'{tag}/{lab}/{spec}/origin_history',p,y,term+['lgm_disconnected'],[(F,ORIGIN),(B,ORIGIN),(F,'lgm_disconnected')],focus+[F+':lgm_disconnected'])
      qq=q.dropna(subset=[A,A+'_n'])
      add(f'{tag}/{lab}/{spec}/assurance_origin',qq,y,term+[A,A+'_n'],[(F,B),(F,A),(A,'fragment'),(F,ORIGIN),(A,ORIGIN),('fragment',ORIGIN),(A,'fragment',ORIGIN)],[F,F+':'+ORIGIN,A+':fragment',A+':fragment:'+ORIGIN])
   for label,q in [('oceanic',b),('continental',a),('shelf',a[a.origin.eq('shelf')]),('fragment',a[a.origin.eq('fragment')]),('strict_area',w[w.strict_area.eq(1)]),('two_sources',w[w.source_count.ge(2)])]:
    for spec,g in [('full',G),('reduced',D)]:
     if label in ['strict_area','two_sources']:
      add(f'{tag}/{label}/{spec}/origin',q,y,g+[F,B,ORIGIN],[(F,ORIGIN),(B,ORIGIN)],[F,F+':'+ORIGIN])
      continue
     add(f'{tag}/{label}/{spec}/joint',q,y,g+[F,B],[],[F,B,'outer_gap','fragment','climate_heterogeneity'],delete=(panel=='climate' and label=='oceanic' and spec=='full'))
     if panel in ['climate','dated']:
      add(f'{tag}/{label}/{spec}/assurance',q,y,g+[F,B,A,A+'_n'],[(F,B),(F,A),(A,'fragment')],[F,B,F+':'+A,A+':fragment'])
      if panel=='climate':
       add(f'{tag}/{label}/{spec}/size',q,[x for x in y if x!='native_log'],g+[F,B,'log_n'],[],[F,B])
 # Compare classification choices without transferring archipelago labels to islands.
 for lev in ['moderate','strict']:
  y=DEMO+['climate_log'];G=GEO+RAW+['mean_cells'];D=RED+['mean_cells']
  base=eligible(sel(z[z.panel.eq('climate')],lev),y,G+[F,B])
  for lab in ['origin_gift','origin_combined','origin_agree','origin_documented','origin_manual_LGM','origin_gift_LGM']:
   w=base.dropna(subset=[lab]).copy();w[ORIGIN]=w[lab].eq('oceanic').astype(float);tag=f'{lev}/climate/alternative/{lab}'
   ss[tag]={'all':summary(qrepeat(w)), 'oceanic':summary(qrepeat(w[w[ORIGIN].eq(1)])), 'continental':summary(qrepeat(w[w[ORIGIN].eq(0)]))}
   for spec,g in [('full',G),('reduced',D)]:
    add(f'{tag}/{spec}/origin',w,y,g+[F,B,ORIGIN],[(F,ORIGIN),(B,ORIGIN)],[F,B,F+':'+ORIGIN,B+':'+ORIGIN])
    a=w[w[ORIGIN].eq(1)]
    add(f'{tag}/{spec}/oceanic',a,y,g+[F,B],[],[F,B,'fragment','climate_heterogeneity'])
    add(f'{tag}/{spec}/continental',w[w[ORIGIN].eq(0)],y,g+[F,B],[],[F,B,'fragment','climate_heterogeneity'])
  # Oceanic emergence age only in manually assigned oceanic islands, provenance
  # retained. Age is island age, not lineage arrival time; not a speciation rate.
  a=base[base.origin_manual.eq('oceanic') & base.age_Ma.gt(0)].copy();a['log_island_age']=np.log(a.age_Ma)
  ss[f'{lev}/climate/age']={'support':summary(qrepeat(a))}
  for spec,g in [('full',G),('reduced',D)]:
   add(f'{lev}/climate/age/{spec}/same_rows',a,y,g+[F,B],[],[F,B,'fragment','climate_heterogeneity'])
   add(f'{lev}/climate/age/{spec}/age_adjusted',a,y,g+[F,B,'log_island_age'],[],[F,B,'fragment','climate_heterogeneity','log_island_age'])
   add(f'{lev}/climate/age/{spec}/interaction',a,y,g+[F,B,'log_island_age'],[(F,'log_island_age')],[F,B,F+':log_island_age','log_island_age'])
   # Cluster by published archipelago rather than spatial block as sensitivity.
   # Same repeated genera and outcomes; if fewer than 8 archipelagos no fit.
   v=a.dropna(subset=['archipelago']).copy();v['block']=v.archipelago
   add(f'{lev}/climate/age/{spec}/archipelago_cluster',v,y,g+[F,B,'log_island_age'],[],[F,B,'log_island_age'])
 d=dict(results=rr,moments=mm,support=ss,slopes=sl,sensitivity=dels)
 (O/'origin_results.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('fits',len(mm),'attempts',len(rr),flush=True)
 for k,r in rr.items():
  if '/climate/' in k and any(a in k for a in ['/classified/full/origin','/common_FD/full/origin','/oceanic/full/joint','/oceanic/reduced/joint','/continental/full/joint','/oceanic/full/assurance']):
   print(k,r['status'],r['support'])
   if r['status']=='fit':print({f:{y:x for y,x in a.items() if y in RESP} for f,a in r['coefficients'].items() if f in [F,F+':'+ORIGIN,A+':fragment']},sl.get(k),flush=True)
if __name__=='__main__':main()
