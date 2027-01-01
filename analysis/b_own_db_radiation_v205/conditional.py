"""Condition-dependent FD associations, on common observed AF/FD support.
Region FE comparison holds specification fixed, including AF x terrain.
Quantiles from same repeated-genus weighted fit carrier; marginal slope
contrast uses cluster cross-products; not fitted causal effects."""
from macro import *
from scipy.stats import t
def standardized_q(w,col,qs):
 weights=1/w.groupby('island_id').island_id.transform('size')
 a=w[col].to_numpy();mu=np.average(a,weights=weights);sd=np.sqrt(np.average((a-mu)**2,weights=weights))
 ii=np.argsort(a);cdf=(np.cumsum(weights.to_numpy()[ii])-.5*weights.to_numpy()[ii])/weights.sum()
 return [(float(v),float((v-mu)/sd)) for v in np.interp(qs,cdf,a[ii])]
def slope(m,y,a):
 xx=np.array(m['xx']);iv=np.linalg.inv(xx);coef=np.linalg.solve(xx,m['xy']);j=m['outcomes'].index(y)
 v=np.zeros(len(m['terms']));v[m['terms'].index(F)]=1;v[m['terms'].index(F+':expanded_af')]=a
 b=float(v@coef[:,j]);r={'beta':b}
 for scope,H in m['meat'].items():
  G=m['clusters'][scope];se=np.sqrt(max(0,v@iv@np.array(H[j])@iv@v*G/(G-1)));ci=t.ppf(.975,G-1)*se;r[scope]=[b-ci,b+ci]
 return r
def main():
 z=pd.read_csv(O/'macro_carrier.csv.gz',low_memory=False);rr={};mm={};ss={};sl={}
 for lev in ['moderate','strict']:
  y=DEMO+['climate_log'];G=GEO+RAW+['mean_cells'];R=RED+['mean_cells'];a='expanded_af'
  w=sel(z[z.panel.eq('climate')],lev);w=eligible(w,y,G+[F,B,a,a+'_n']);w=w[w.groupby('genus').island_id.transform('nunique').ge(2)].copy()
  med=standardized_q(w,a,[.5])[0][0];lo=w[w[a]<=med];hi=w[w[a]>med]
  # Weighted 10th/90th percentiles ensure common empirical FD exposure.
  a1=standardized_q(lo,F,[.1,.9]);a2=standardized_q(hi,F,[.1,.9]);L=max(a1[0][0],a2[0][0]);U=min(a1[1][0],a2[1][0]);v=w[w[F].between(L,U)] if U>L else w.iloc[:0]
  ss[lev]={'af_median':med,'FD_common_support':[L,U],'full_rows':len(w),'trim_rows':len(v),'trim_islands':v.island_id.nunique()}
  for sub,q in [('all',w),('overlap',v)]:
   q=q[q.groupby('genus').island_id.transform('nunique').ge(2)].reset_index(drop=True)
   g=pd.get_dummies(pd.Categorical(q.block),dtype=float,drop_first=True);g.columns=['region_'+str(i) for i in range(g.shape[1])]
   q=pd.concat([q,g],axis=1)
   for ctag,c in [('full',G),('reduced',R)]:
    for rtag,cs in [('noregion',c),('region',c+list(g.columns))]:
     k=f'{lev}/{sub}/{ctag}/{rtag}';terms=cs+[F,B,a,a+'_n'];inter=[(F,B),(F,a),(a,'fragment')]
     r,m=fit(q,y,terms,inter,[F,B,a,F+':'+B,F+':'+a,a+':fragment']);rr[k]=r
     if m is None:continue
     mm[k]=m
     if F+':'+a not in m['terms']:continue
     qs=standardized_q(q,a,[.25,.75])
     sl[k]={}
     for lab,(raw,sd) in zip(['low_q25','high_q75'],qs):
      sl[k][lab]={'raw_autofertility':raw,'standardized_af':sd,'backup_at_weighted_mean':True,'slopes':{resp:slope(m,resp,sd) for resp in ['endemic_log','endemic_odds','climate_log','endemic_log_minus_climate_log']}}
 d=dict(results=rr,moments=mm,support=ss,slopes=sl)
 (O/'conditional_results.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('conditional',len(mm),'of',len(rr),ss)
 for k,v in rr.items():
  if v['status']=='fit':
   print(k,'n',v['support']['rows'],v['support']['islands'],'FDxAF contrast',v['coefficients'][F+':expanded_af']['endemic_log_minus_climate_log'],sl.get(k))
if __name__=='__main__':main()
