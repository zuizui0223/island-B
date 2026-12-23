import numpy as np
import pandas as pd
from scipy import stats
def coef(d,feature,formula):
 if len(d)<20 or d[feature].nunique()<3 or d.site.nunique()<4:return None
 terms=[x.strip() for x in formula.split('~')[1].split('+')]
 def fit(x):
  cols=[np.ones(len(x))];names=['Intercept']
  for term in terms:
   if term.startswith('C('):
    name=term[2:-1];dum=pd.get_dummies(x[name],drop_first=True,dtype=float)
    cols.extend(dum.to_numpy().T);names.extend([name+'_'+str(y) for y in dum.columns])
   else:cols.append(x[term].to_numpy());names.append(term)
  X=np.column_stack(cols);y=x.y.to_numpy();b,_,rank,_=np.linalg.lstsq(X,y,rcond=None)
  if rank!=X.shape[1] or len(y)-rank<5:return None
  return X,y,b,names
 f=fit(d)
 if f is None:return None
 X,y,b,names=f;i=names.index(feature);nb=len(b);ng=d.site.nunique()
 resid=y-X@b; bread=np.linalg.inv(X.T@X)
 def cluster(keys):
  keys=pd.Series(list(keys));gcount=keys.nunique();meat=np.zeros((nb,nb))
  if gcount<2:return None
  for g in keys.unique():
   ix=keys.map(lambda k:k==g).to_numpy();score=X[ix].T@resid[ix];meat+=np.outer(score,score)
  return bread@meat@bread*(gcount/(gcount-1))*((len(d)-1)/(len(d)-nb))
 vc=cluster(d.site)
 vsp=cluster(d.code);vboth=cluster(zip(d.site,d.code));two_ci=None
 if vsp is not None and vboth is not None:
  v2=(vc+vsp-vboth)[i,i]
  if v2>0:
   c2=float(stats.t.ppf(.975,min(ng,d.code.nunique())-1));two_ci=[float(b[i]-c2*np.sqrt(v2)),float(b[i]+c2*np.sqrt(v2))]
 se=np.sqrt(max(0,vc[i,i]));c=float(stats.t.ppf(.975,ng-1))
 if se<=0:return None
 def loo(col):
  vals=[]
  for x in d[col].unique():
   z=d[d[col]!=x]
   if z[feature].nunique()<3:continue
   f=fit(z)
   if f is not None:vals.append(float(f[2][f[3].index(feature)]))
  return dict(n=len(vals),positive=sum(v>0 for v in vals),min=min(vals) if vals else None,max=max(vals) if vals else None)
 return dict(n=len(d),sites=ng,species=d.code.nunique(),networks=d.network.nunique(),beta=float(b[i]),cluster_site_ci=[float(b[i]-c*se),float(b[i]+c*se)],cluster_site_species_ci=two_ci,p_site_cluster=float(2*stats.t.sf(abs(b[i]/se),ng-1)),leave_site=loo('site'),leave_species=loo('code') if d.code.nunique()>1 else None)
