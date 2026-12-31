"""Equal-island analysis of realized partitioning; within-study floral contrast."""
import argparse,json,pathlib
import numpy as np,pandas as pd
from scipy.stats import t
CORE=['bg_visitors','bg_plants','degree','degree_max','focal_classified','bg_classified']
GEO=['area','outer_gap','nearest_island','abs_lat','relief','fragment','climate_heterogeneity']
def count(d):
 return dict(rows=len(d),networks=len(d[['island_id','study']].drop_duplicates()),islands=d.island_id.nunique(),studies=d.study.nunique(),blocks=d.block.nunique())
def fit(data,y,cols,term,within=False,inter=None,min_blocks=8):
 d=data.replace([np.inf,-np.inf],np.nan).dropna(subset=[y]+cols).copy()
 if within:
  key=d.island_id+'|'+d.study
  # At least two distinct trait states in the network (same-support contrast).
  d=d[d.groupby(key)[term].transform('nunique').ge(2)].copy()
 n=count(d);r={**n,'outcome':y,'status':'insufficient support','within_network':within}
 if n['blocks']<min_blocks or n['studies']<8 or n['networks']<max(20,2*len(cols)) or n['rows']<max(25,3*len(cols)):return r,None
 key=d.island_id+'|'+d.study
 # Equal islands, equal networks within an island, equal rows within network.
 w=(1/d.groupby(key).island_id.transform('size')/d.groupby('island_id').study.transform('nunique')).to_numpy()
 w=w/w.mean()
 def standard(a):
  m=np.average(a,axis=0,weights=w);s=np.sqrt(np.average((a-m)**2,axis=0,weights=w));return m,s
 X=d[cols].to_numpy(float);m,s=standard(X);keep=[c for c,v in zip(cols,s) if v>1e-10]
 if term not in keep or (inter and any(v not in keep for v in inter)):return {**r,'status':'constant'},None
 X=pd.DataFrame((d[keep].to_numpy(float)-m[s>1e-10])/s[s>1e-10],columns=keep)
 if inter:X[':'.join(inter)]=X[inter[0]]*X[inter[1]]
 yy=d[y].to_numpy(float);my,sy=standard(yy)
 if sy<1e-10:return {**r,'status':'constant response'},None
 yy=(yy-my)/sy
 if within:
  h=key.to_numpy()
  X=X-X.groupby(h).transform('mean')
  yy=yy-pd.Series(yy).groupby(h).transform('mean').to_numpy()
  X=X.loc[:,np.sqrt(np.mean(X.to_numpy()**2,axis=0))>1e-10]
 else:X.insert(0,'intercept',1.)
 terms=[term]+([':'.join(inter)] if inter else [])
 if any(v not in X for v in terms):return {**r,'status':'no within-network variation'},None
 A=X.to_numpy(float);aw=A*np.sqrt(w[:,None]);yw=yy*np.sqrt(w);k=A.shape[1]
 if np.linalg.matrix_rank(aw)<k or np.linalg.cond(aw)>1e5:return {**r,'status':'singular'},None
 xx=aw.T@aw;xy=aw.T@yw;inv=np.linalg.inv(xx);b=inv@xy
 score=A*((yy-A@b)*w)[:,None]
 meat={};clusters={};delrange={};coef={}
 for name,g in [('geographic',d.block),('study',d.study)]:
  groups=g.to_numpy();sums=pd.DataFrame(score).groupby(groups).sum().to_numpy();m=len(sums);clusters[name]=m;meat[name]=(sums.T@sums).tolist()
  # Large-cluster correction; block count, not dyad count, controls t inference.
  V=inv@(sums.T@sums*m/(m-1))@inv
  for v in terms:
   j=X.columns.get_loc(v);se=np.sqrt(max(0,V[j,j]));crit=t.ppf(.975,m-1)
   coef.setdefault(v,{})[name]={'beta':float(b[j]),'se':float(se),'ci':[float(b[j]-crit*se),float(b[j]+crit*se)],'p':float(2*t.sf(abs(b[j]/se),m-1)) if se>0 else None}
  # deletion on the original scaling, retaining all fixed effects demeaning
  # for remaining whole studies / blocks.
  vs=[]
  for val in np.unique(groups):
   z=groups!=val;aa=aw[z];bb=yw[z]
   if np.linalg.matrix_rank(aa)==k:vs.append(np.linalg.lstsq(aa,bb,rcond=None)[0])
  if vs:
   vs=np.array(vs);delrange[name]={v:[float(vs[:,X.columns.get_loc(v)].min()),float(vs[:,X.columns.get_loc(v)].max())] for v in terms}
 r.update(status='fit',coefficients=coef,deletion_range=delrange,outcome_sd=float(sy))
 moments=dict(columns=X.columns.tolist(),xx=xx.tolist(),xy=xy.tolist(),meat=meat,clusters=clusters)
 return r,moments
def main(p,out):
 d=pd.read_csv(p/'v184_observed_dyads.csv.gz');d['alpha_minus_beta']=d.alpha-d.beta
 res={};mom={};base=['background_FD']+CORE
 def add(k,q,y,c,term='background_FD',within=False,inter=None):
  a,b=fit(q,y,c,term,within,inter);res[k]=a
  if b is not None:mom[k]=b
 # Mean over all eligible dyads within each network, then equal island/study
 # weight. Matched alpha and beta outcome data identical.
 numeric=['background_FD']+CORE+GEO+['alpha','beta','cross','excess_beta','identity','null_beta','alpha_minus_beta']
 for scope,w in d.groupby('scope'):
  for subset,q in [('all',w),('degree3',w[w.degree.ge(np.log(4)-1e-9)]),('congeneric',w[w.same_genus])]:
   if not len(q):continue
   a=q.groupby(['island_id','study','block'])[numeric].mean().reset_index()
   for spec,c in [('baseline',base),('geography',base+GEO)]:
    a0=a.dropna(subset=c)
    for y in ['alpha','beta','excess_beta','identity','cross','alpha_minus_beta']:
     add(f'{scope}/{subset}/{spec}/{y}',a0,y,c)
  # Plant trait differentiation versus visitor partition within same study,
  # not evidence of floral divergence causing reproductive isolation.
  for ax in ['color','form','symmetry','AF_code','AF_rank']:
   q=w[w[ax].notna()].copy()
   if ax in ['color','form','symmetry']:q=q[q[ax].isin([0.,1.])]
   q['same_genus_control']=q.same_genus.astype(float)
   for y in ['alpha','beta','excess_beta']:
    add(f'{scope}/within/{ax}/{y}',q,y,[ax]+base+['same_genus_control'],ax,True,('background_FD',ax))
 # Report raw matched mean by island (no test), and network sizes.
 support={}
 w=d[d.scope.eq('visitation')]
 for name,q in [('all',w),('degree3',w[w.degree.ge(np.log(4)-1e-9)]),('congeneric',w[w.same_genus])]:
  if q.empty:continue
  a=q.groupby(['island_id','study'])[['background_FD','alpha','beta','null_beta','excess_beta','identity','cross']].mean().groupby('island_id').mean()
  support[name]={**count(q),'equal_island_means':a.mean().to_dict()}
 rec={'models_attempted':len(res),'models_fitted':len(mom),'descriptive':support,'models':res,'moments':mom}
 (out/'models.json').write_text(json.dumps(rec,indent=2,allow_nan=False,default=lambda x:x.item()))
 print(json.dumps({k:v for k,v in rec.items() if k not in ['models','moments']},indent=2,default=lambda x:x.item()))
 for k,r in res.items():
  if r['status']=='fit':
   z={v:round(c['geographic']['beta'],3) for v,c in r['coefficients'].items()}
   ci={v:[round(x,3) for x in c['geographic']['ci']] for v,c in r['coefficients'].items()}
   print(k,r['rows'],r['islands'],r['blocks'],z,ci,r['deletion_range']['geographic'])
  else:print(k,r['status'],r['rows'],r['blocks'])
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);v=a.parse_args();main(v.private,v.out)
