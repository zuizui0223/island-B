"""Joint weighted macroecological associations; anonymous sufficient moments for replay."""
from pathlib import Path
import json,gzip,hashlib
import pandas as pd,numpy as np
from scipy.stats import t
O=Path('private_inputs/v220_owner');H=Path(__file__).resolve().parent
def support(d):
 return dict(units=len(d),pairs=int(d.pair.nunique()),islands=len(set(d.i)|set(d.j)),genera=int(d.genus.nunique()),blocks=int(d.block.nunique()))
def summary(d,ys):
 v=d.groupby(['block','pair'])[ys].mean().groupby('block').mean()
 r={}
 for c in ys:
  x=v[c].dropna().to_numpy();u=x.mean() if len(x) else np.nan
  if len(x)>1:
   se=t.ppf(.975,len(x)-1)*x.std(ddof=1)/np.sqrt(len(x));ci=[u-se,u+se]
  else:ci=None
  r[c]={'mean':float(u) if len(x) else None,'ci':ci,'positive':int((x>0).sum()),'blocks':len(x)}
 return {'support':support(d),'values':r}
def fit(d,ys,xs,inter,weight,within=False):
 d=d.dropna(subset=ys+xs).copy()
 sup=support(d)
 if sup['units']<max(30,5*(len(xs)+len(inter)+1)) or sup['blocks']<4 or sup['pairs']<10 or sup['genera']<5:return {'status':'insufficient','support':sup},None
 w=(1/d.groupby('pair').pair.transform('size')).to_numpy()
 if weight=='arch':w/=d.groupby('block').pair.transform('nunique').to_numpy()
 w*=len(w)/w.sum()
 def std(M):
  mu=np.average(M,axis=0,weights=w);sd=np.sqrt(np.average((M-mu)**2,axis=0,weights=w))
  return (M-mu)/np.where(sd>1e-10,sd,1),sd
 X,s=std(d[xs].to_numpy());Yraw=d[ys].to_numpy();Y,sy=std(Yraw)
 if (sy<1e-10).any():return {'status':'constant response','support':sup},None
 if (s<1e-10).any():return {'status':'constant covariate','support':sup},None
 Z=[X]
 for a,b in inter:Z.append((X[:,xs.index(a)]*X[:,xs.index(b)])[:,None])
 X=np.c_[np.ones(len(X)),np.column_stack(Z)];terms=['intercept']+xs+[a+':'+b for a,b in inter]
 outs=ys+['delta_'+ys[0]+'_'+y for y in ys[1:]]
 # Standardized responses, paired contrast coefficients avoid 'one significant one not' logic.
 Y=np.c_[Y,*[Y[:,0]-Y[:,i] for i in range(1,len(ys))]]
 # also raw responses and raw paired differences on common bounded scale
 if all(y in ['tax','flower','guild','visitor_tax'] for y in ys):
  Y=np.c_[Y,Yraw,*[Yraw[:,0]-Yraw[:,i] for i in range(1,len(ys))]];outs+=['raw_'+y for y in outs.copy()]
 if within:
  z=pd.Categorical(d.block).codes;den=np.bincount(z,weights=w)
  def dm(A):return A-np.column_stack([np.bincount(z,weights=w*A[:,j])/den for j in range(A.shape[1])])[z]
  X=dm(X[:,1:]);Y=dm(Y);terms=terms[1:]
 X*=np.sqrt(w)[:,None];Y*=np.sqrt(w)[:,None]
 xx=X.T@X;xy=X.T@Y
 if np.linalg.cond(xx)>1e7:return {'status':'collinear','support':sup},None
 inv=np.linalg.inv(xx);B=inv@xy;R=Y-X@B;meat={};clusters={};coefs={}
 for cl in ['block','genus']:
  z=pd.Categorical(d[cl]).codes;G=z.max()+1;clusters[cl]=int(G);M=[]
  for j in range(Y.shape[1]):
   U=np.column_stack([np.bincount(z,weights=X[:,k]*R[:,j],minlength=G) for k in range(X.shape[1])]);M.append(U.T@U)
  meat[cl]=np.array(M)
 for k,a in enumerate(terms):
  coefs[a]={}
  for j,b in enumerate(outs):
   c={'beta':float(B[k,j])}
   for cl,M in meat.items():
    G=clusters[cl];se=t.ppf(.975,G-1)*np.sqrt(max(0,(inv@M[j]@inv)[k,k]*G/(G-1)));c[cl]=[float(B[k,j]-se),float(B[k,j]+se)]
   coefs[a][b]=c
 # Leave-one-archipelago point estimates using cross-products without re-standardization.
 loo={}
 for block,ix in d.groupby('block',sort=False).indices.items():
  x=X[ix];y=Y[ix];xx0=xx-x.T@x
  if np.linalg.cond(xx0)<1e7:
   b=np.linalg.solve(xx0,xy-x.T@y);loo[str(block)]=b.tolist()
 return {'status':'fit','support':sup,'coef':coefs,'loo_n':len(loo),'loo_bounds':{a:{b:[float(min(v[k][j] for v in loo.values())),float(max(v[k][j] for v in loo.values()))] for j,b in enumerate(outs)} for k,a in enumerate(terms)} if loo else {}},dict(terms=terms,outcomes=outs,xx=xx.tolist(),xy=xy.tolist(),meat={k:v.tolist() for k,v in meat.items()},clusters=clusters)
def main():
 b=pd.read_csv(O/'broad220_null.csv.gz',low_memory=False);d=pd.read_csv(O/'direct220_null.csv.gz',low_memory=False)
 rec=json.loads((O/'carrier_receipt.json').read_text());results={};mom={};summ={}
 def add(tag,q,ys,xs,inter=[],weight='pair',within=False):
  r,m=fit(q,ys,xs,inter,weight,within);results[tag]=r
  if m:mom[tag]=m
 for label,base in [('broad',b),('direct_m1',d[d.gate.eq(1)]),('direct_m2',d[d.gate.eq(2)])]:
  for ori,z in [('all',base),('oceanic',base[base.origin.eq('oceanic')])]:
   for gate,q in [('main',z),('both2',z[z.n_a.ge(2)&z.n_b.ge(2)]),('coverage50',z[z.coverage.ge(.5)])]:
    if label=='broad' and gate=='both2':continue
    q=q.copy();q['logn']=np.log1p(q.n_a+q.n_b);q['n_asym']=abs(np.log1p(q.n_a)-np.log1p(q.n_b));q['oceanic']=q.origin.eq('oceanic').astype('float')
    tag=label+'/'+ori+'/'+gate
    ys=['tax','flower']+(['guild','visitor_tax'] if label!='broad' else [])
    q['tax_minus_flower']=q.tax-q.flower
    if 'guild' in q:q['visitor_minus_guild']=q.visitor_tax-q.guild;q['tax_minus_guild']=q.tax-q.guild
    ds=ys+['tax_minus_flower','flower_tv_null','flower_tv_excess']+(['visitor_minus_guild','tax_minus_guild'] if 'guild' in q else [])
    summ[tag]=summary(q,ds)
    r=q[q['replace']].dropna(subset=['flower_excess']);summ[tag+'/replacement']=summary(r,['flower_cross','flower_null','flower_excess'])
    for frag in (['frag250','frag500'] if gate=='main' else ['frag250']):
     geo=['dist','area','area_asym','outer',frag,'het','coverage','logn','n_asym']+(['oceanic'] if ori=='all' else [])
     if label!='broad':geo+=['degree']
     add(tag+'/'+frag+'/geo',q,ys,geo)
     if gate=='main' and label=='broad':
      add(tag+'/'+frag+'/geo_within_arch',q,ys,[x for x in geo if x!='oceanic'],within=True)
      add(tag+'/'+frag+'/geo_null',q,['flower_tv_excess'],geo)
     f=q.dropna(subset=['fd','poolrich','poolgap'])
     add(tag+'/'+frag+'/shared_geo',f,ys,geo)
     tt=geo+['fd','poolrich','poolgap']
     add(tag+'/'+frag+'/joint',f,ys,tt)
     if gate=='main':add(tag+'/'+frag+'/joint_within_arch',f,ys,[x for x in tt if x!='oceanic'],within=True)
     add(tag+'/'+frag+'/interaction',f,ys,tt,[('fd','dist'),('fd',frag)])
     # conditional on realized geographic turnover; not interpreted as causal mediation
     add(tag+'/'+frag+'/conditional_tax',f,ys[1:],tt+['tax'],[('fd','tax')])
     if frag=='frag250':
      add(tag+'/'+frag+'/equal_arch',f,ys,tt,weight='arch')
      add(tag+'/'+frag+'/replacement_null',r,['flower_excess'],tt)
      add(tag+'/'+frag+'/profile_null',f,['flower_tv_excess'],tt)
      add(tag+'/'+frag+'/strict_fraction',f[f.known_frac.ge(.8)],['strict_frac','flower']+(['guild'] if label!='broad' else []),tt)
    print(tag,summ[tag]['support'],flush=True)
 # GBIF-derived residual climate disparity on exact common carrier, supplementary
 p=pd.read_csv('private_inputs/v216_owner/carrier_broad_updated.csv.gz',low_memory=False)
 p=p[~p.conspecific&p.strict_known].copy()
 # grain genus x island pair, identical pairs for all responses
 p['pair']=p.island_id;p['tax']=p.disjoint.astype(float);p['flower']=p.color_symmetry;p['strict_frac']=p.strict.astype(float)
 for ori,q in [('all',p),('oceanic',p[p.origin.eq('oceanic')])]:
  for scale,w in [('within',q[q.between.eq(0)]),('between',q[q.between.eq(1)])]:
   ys=['strict_frac','flower','climate_res']+(['tax'] if scale=='between' else [])
   tt=['fd','pool_log_visitors','area','outer_gap','nearest_island','fragment','climate_heterogeneity','log_cells']+(['log_distance'] if scale=='between' else [])
   w=w.dropna(subset=ys+tt);w=w.groupby(['block','origin','pair','genus','i','j'])[ys+tt].mean().reset_index()
   add('climate_pair/'+ori+'/'+scale,w,ys,tt,[('fd','fragment')])
 v={'receipt':rec,'summaries':summ,'models':results,'moments':mom}
 (O/'result220.json.gz').write_bytes(gzip.compress(json.dumps(v,allow_nan=False,separators=(',',':')).encode(),mtime=0));print('fits',len(mom),'attempted',len(results))
if __name__=='__main__':main()
