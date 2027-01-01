"""Geographic effect modification and region-adjusted differential response.
Use exactly the same B-owned carrier; hold all controls and outcomes constant
for full/region comparisons. No geographic block is relabeled as oceanic."""
from macro import *
def main():
 z=pd.read_csv(O/'macro_carrier.csv.gz',low_memory=False)
 rr={};mm={};ss={}
 def add(tag,w,y,c,inter,focus):
  r,m=fit(w,y,c,inter,focus);rr[tag]=r
  if m is not None:mm[tag]=m
 for lev in ['moderate','strict']:
  for panel in ['climate','dated','color_augmented']:
   w=sel(z[z.panel.eq(panel)],lev)
   y=['endemic_log','endemic_odds','native_log','nonendemic_log','climate_log']+(['split_density','BM','OU'] if panel=='dated' else [])+(['floral'] if panel=='color_augmented' else [])
   G=GEO+RAW+['mean_cells'];R=RED+['mean_cells']
   w=eligible(w,y,G+[F,B])
   # Isolation and terrain interactions are separate conditional hypotheses.
   for spec,c in [('reduced',R),('full',G)]:
    for mod in ['outer_gap','nearest_island','fragment','climate_heterogeneity']:
     focus=[F,B,mod,F+':'+mod,B+':'+mod]
     add(f'{lev}/{panel}/{spec}/{mod}',w,y,c+[F,B],[(F,mod),(B,mod)],focus)
    q=eligible(w,y,c+[F,B,'expanded_af','expanded_af_n'])
    for mod in ['outer_gap','nearest_island','fragment','climate_heterogeneity']:
     a='expanded_af'
     focus=[F,B,a,F+':'+a,a+':'+mod]
     add(f'{lev}/{panel}/{spec}/af_{mod}',q,y,c+[F,B,a,a+'_n'],[(F,a),(a,mod)],focus)
   # Region fixed effects. Factors kept in aggregate as anonymous design
   # indices, no geographic labels. Contrast across lineages within blocks.
   w=w.reset_index(drop=True)
   g=pd.get_dummies(pd.Categorical(w.block),dtype=float,drop_first=True)
   g.columns=['region_'+str(i) for i in range(g.shape[1])]
   w=pd.concat([w,g],axis=1)
   for spec,c in [('full',G),('reduced',R)]:
    for mode,cc in [('noregion',c),('region',c+list(g.columns))]:
     add(f'{lev}/{panel}/{spec}/{mode}/joint',w,y,cc+[F,B],[],[F,B])
     q=eligible(w,y,cc+[F,B,'expanded_af','expanded_af_n'])
     add(f'{lev}/{panel}/{spec}/{mode}/assurance',q,y,cc+[F,B,'expanded_af','expanded_af_n'],[(F,'expanded_af'),(F,B)],[F,B,F+':expanded_af',F+':'+B])
 d=dict(results=rr,moments=mm,support=ss)
 (O/'geo_results.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('geo fits',len(mm),'attempts',len(rr),flush=True)
 for k,v in rr.items():
  if v['status']=='fit' and '/climate/' in k and ('region/joint' in k or '/full/fragment' in k or '/full/climate_heterogeneity' in k):
   print(k,v['support'],{f:{y:r for y,r in a.items() if y in ['endemic_log','climate_log','endemic_log_minus_climate_log']} for f,a in v['coefficients'].items() if f in [F,B,F+':fragment',F+':climate_heterogeneity']},flush=True)
if __name__=='__main__':main()
