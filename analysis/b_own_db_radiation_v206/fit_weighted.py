"""Macro comparisons of matched richness, climate/flower disparity and sampled tree rates."""
import argparse,pathlib,json,gzip
import numpy as np,pandas as pd
from scipy.stats import t
GEO=['area','outer_gap','nearest_island','relief','fragment','climate_heterogeneity','abs_lat','effort']
def stats(M):
 X=np.array(M['xx']);Y=np.array(M['xy']);iv=np.linalg.inv(X);B=iv@Y
 out={}
 for j,name in enumerate(M['terms']):
  if name not in M['focus']:continue
  out[name]={}
  for k,y in enumerate(M['outcomes']):
   a={'beta':float(B[j,k])}
   for scope,H in M['meat'].items():
    G=M['clusters'][scope];V=iv@np.array(H[k])@iv*G/(G-1);se=float(np.sqrt(max(0,V[j,j])));q=t.ppf(.975,G-1)
    a[scope]=[float(B[j,k]-q*se),float(B[j,k]+q*se)]
   out[name][y]=a
 return out
def fit(w,outs,terms,interactions,focus,weight_col=None):
 q=w.dropna(subset=outs+terms).copy()
 # within-genus comparisons: same genus on >=2 islands, use repeated native lineages only.
 q=q[q.groupby('genus').island_id.transform('nunique').ge(2)].copy()
 support=dict(rows=len(q),islands=q.island_id.nunique(),genera=q.genus.nunique(),blocks=q.block.nunique(),species_rows=int(q.n_species.sum()),endemic_rows=int(q.endemic_n.sum()))
 if len(q)<max(60,4*len(terms)) or min(support['islands'],support['genera'],support['blocks'])<8:return {'status':'insufficient','support':support},None
 weights=(1/q.groupby('island_id').island_id.transform('size')).to_numpy(copy=True)
 if weight_col is not None:
  v=q[weight_col].to_numpy(float);assert np.isfinite(v).all() and (v>0).all();weights*=v
 weights*=len(q)/weights.sum()
 def standard(cols):
  X=q[cols].to_numpy(float);mu=np.average(X,axis=0,weights=weights);sd=np.sqrt(np.average((X-mu)**2,axis=0,weights=weights))
  return (X-mu)/np.where(sd>1e-12,sd,1.),sd
 X,sd=standard(terms);Y,sy=standard(outs)
 if np.any(sy<=1e-12):return {'status':'constant outcome','support':support},None
 # Interactions on standardized original predictors. Same response set and design for all outcomes.
 term=terms.copy()
 for inter in interactions:
  idx=[terms.index(k) for k in inter];X=np.c_[X,np.prod(X[:,idx],axis=1)];term.append(':'.join(inter))
 for y in outs[1:]:
  # signed standardized richness-minus-niche contrast, no extra standardization
  if y!='endemic_fraction':Y=np.c_[Y,Y[:,0]-Y[:,outs.index(y)]]
 outcomes=outs+[outs[0]+'_minus_'+y for y in outs[1:] if y!='endemic_fraction']
 if 'split_density' in outs:
  for y in ['BM','OU']:
   Y=np.c_[Y,Y[:,outs.index('split_density')]-Y[:,outs.index(y)]];outcomes.append('split_density_minus_'+y)
 # Weighted genus fixed effects: exact demeaning.
 gc=pd.Categorical(q.genus).codes;nc=gc.max()+1;den=np.bincount(gc,weights=weights)
 def demean(Z):
  means=np.column_stack([np.bincount(gc,weights=weights*Z[:,k],minlength=nc)/den for k in range(Z.shape[1])])
  return Z-means[gc]
 X=demean(X);Y=demean(Y);keep=np.sqrt(np.average(X**2,axis=0,weights=weights))>1e-9
 # Constant within-genus predictors are unidentifiable; report removal.
 dropped=[term[i] for i in range(len(term)) if not keep[i]];term=[k for k,b in zip(term,keep) if b];X=X[:,keep]
 if not set(focus)&set(term):return {'status':'focus constant','support':support,'dropped':dropped},None
 X=X*np.sqrt(weights)[:,None];Y=Y*np.sqrt(weights)[:,None];xx=X.T@X;xy=X.T@Y
 if np.linalg.matrix_rank(xx)<len(term) or np.linalg.cond(xx)>1e7:return {'status':'collinear','support':support,'condition':float(np.linalg.cond(xx))},None
 beta=np.linalg.solve(xx,xy);res=Y-X@beta;meat={};clusters={}
 for scope in ['block','genus']:
  c=pd.Categorical(q[scope]).codes;G=int(c.max()+1);clusters[scope]=G
  mats=[]
  for j in range(Y.shape[1]):
   u=X*res[:,j,None];U=np.column_stack([np.bincount(c,weights=u[:,k],minlength=G) for k in range(X.shape[1])]);mats.append((U.T@U).tolist())
  meat[scope]=mats
 # Block deletions refit within-genus weighting/standardization held fixed as an influence diagnostic.
 # Demeaning is fixed from the entire matched panel, so not out-of-sample prediction.
 deletion={}
 for b in q.block.unique():
  z=q.block.ne(b).to_numpy();H=X[z].T@X[z]
  if np.linalg.matrix_rank(H)<len(term):continue
  delta=np.linalg.solve(H,X[z].T@Y[z])
  for f in set(focus)&set(term):
   for j,y in enumerate(outcomes):deletion.setdefault(f+'|'+y,[]).append(float(delta[term.index(f),j]))
 M={'terms':term,'outcomes':outcomes,'focus':focus,'xx':xx.tolist(),'xy':xy.tolist(),'clusters':clusters,'meat':meat}
 R={'status':'fit','support':support,'condition':float(np.linalg.cond(xx)),'dropped':dropped,'coefficients':stats(M),'deletion_range':{k:[min(v),max(v)] for k,v in deletion.items()}}
 return R,M
