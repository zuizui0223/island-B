"""Disentangle origin moderation from different FD ranges; full roster and
climate panels, mutually consistent geometry; quadratic FD added before
the origin interaction; no outcome-driven alternative selection."""
from models import *
import models
models.RESP=['endemic_log','nonendemic_log','endemic_odds','climate_log','endemic_log_minus_climate_log','endemic_log_minus_nonendemic_log']
def main():
 z=pd.read_csv(O/'origin_carrier.csv.gz',low_memory=False)
 rr={};mm={};sl={};ss={}
 def add(k,q,y,c,inter,focus):
  a=eligible(q,y,c);r,m=fit(a,y,c,inter,focus);rr[k]=r
  if m is not None:
   mm[k]=m
   if (F,ORIGIN) in inter:sl[k]=slopes(a,m)
 for lev in ['moderate','strict']:
  for panel in ['full','climate']:
   y=DEMO+(['climate_log'] if panel=='climate' else []);G=GEO+RAW+(['mean_cells'] if panel=='climate' else []);D=RED+(['mean_cells'] if panel=='climate' else [])
   base=eligible(sel(z[z.panel.eq(panel)],lev),y,G+[F,B])
   for label in ['origin_manual','origin_gift','origin_combined','origin_agree','origin_documented']:
    w=base.dropna(subset=[label]).copy();w[ORIGIN]=w[label].eq('oceanic').astype(float)
    tag=f'{lev}/{panel}/{label}'
    for spec,g in [('full',G),('reduced',D)]:
     term=g+[F,B,ORIGIN];focus=[F,B,F+':'+ORIGIN,F+':'+F,'fragment','climate_heterogeneity']
     add(f'{tag}/{spec}/linear',w,y,term,[(F,ORIGIN),(B,ORIGIN)],focus)
     add(f'{tag}/{spec}/quadratic',w,y,term,[(F,F),(F,ORIGIN),(B,ORIGIN)],focus)
     # Geological age without missing-as-zero. Islands have known age, not lineage ages.
     if label=='origin_manual':
      a=w[w[ORIGIN].eq(1)&w.age_Ma.gt(0)].copy();a['log_island_age']=np.log(a.age_Ma)
      add(f'{tag}/{spec}/age_same_rows',a,y,g+[F,B],[],[F,B,'fragment','climate_heterogeneity'])
      add(f'{tag}/{spec}/age_adjusted',a,y,g+[F,B,'log_island_age'],[],[F,B,'log_island_age','fragment','climate_heterogeneity'])
      add(f'{tag}/{spec}/age_interaction',a,y,g+[F,B,'log_island_age'],[(F,'log_island_age')],[F,F+':log_island_age','log_island_age'])
      v=w.dropna(subset=['archipelago']).copy();v['block']=v.archipelago
      add(f'{tag}/{spec}/archipelago_cluster',v,y,term,[(F,ORIGIN),(B,ORIGIN)],[F,B,F+':'+ORIGIN])
  print(lev,'finished',len(rr),len(mm),flush=True)
 (O/'extension_results.json.gz').write_bytes(gzip.compress(json.dumps(dict(results=rr,moments=mm,slopes=sl),allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 for k,r in rr.items():
  if r['status']=='fit' and ('/origin_manual/full/' in k or '/origin_agree/full/quadratic' in k):
   co=r['coefficients'];print(k,r['support'],{f:{y:[round(v['beta'],3),[round(x,3) for x in v['block']],[round(x,3) for x in v['genus']]] for y,v in c.items() if y in ['endemic_log','nonendemic_log','endemic_odds','climate_log','endemic_log_minus_climate_log','endemic_log_minus_nonendemic_log']} for f,c in co.items() if f in [F,F+':'+ORIGIN,F+':'+F,'log_island_age']},flush=True)
if __name__=='__main__':main()
