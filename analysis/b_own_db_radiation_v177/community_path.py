"""Region-balanced test of FD -> mating-system association, not repeated pair rows."""
import argparse,gzip,json,pathlib
import numpy as np,pandas as pd
from scipy.stats import t
def verify_m(m):
 X=np.array(m['xx']);xy=np.array(m['xy']);inv=np.linalg.inv(X);b=inv@xy;g=m['blocks'];n=m['n'];k=len(b)
 v=inv@np.array(m['meat'])@inv*g/(g-1)*(n-1)/(n-k)
 se=np.sqrt(np.maximum(np.diag(v),0));crit=t.ppf(.975,g-1)
 return {a:{'beta':float(x),'se':float(s),'lower':float(x-crit*s),'upper':float(x+crit*s),'p':float(2*t.sf(abs(x/s),g-1)) if s>0 else 1.} for a,x,s in zip(m['cols'],b,se)}
def run(p,out):
 d=pd.read_csv(p/'v177_pairs.csv.gz')
 r={};m={}
 for prot,dd in d.groupby('protocol'):
  for endpoint in ['ctx_genetic_selfing','ctx_SC','assurance_rank']:
   en=endpoint+'_n'
   for fd in ['FD_projected','FD_local']:
    # Equal-weight each region, first equal-weight genera within region.
    # Primary geography/effort covariates; reduced local adjusted fit if support.
    x0=[fd,'area','outer_gap','abs_lat','within_climate',fd+'_log_visitors',en]
    x1=x0+['inner_gap','within_fragment',fd+'_log_studies']
    for mode,x in [('minimal',[fd,'area','outer_gap','abs_lat',fd+'_log_visitors']),('reduced',x0),('full',x1)]:
     key=f'{prot}/{endpoint}/{fd}/{mode}'
     u=dd.dropna(subset=[endpoint]+x).groupby(['region','block','genus'],as_index=False)[[endpoint]+x].mean()
     u=u.groupby(['region','block'],as_index=False)[[endpoint]+x].mean()
     # Climate and fragmentation still included in full; no focal-genus duplication.
     if len(u)<max(20,3*(len(x)+1)) or u.block.nunique()<8:
      r[key]={'status':'support insufficient','n':len(u),'blocks':u.block.nunique()};continue
     sd=u[x].std(ddof=0)
     if (sd<1e-12).any() or u[endpoint].std(ddof=0)<1e-12:
      r[key]={'status':'constant','n':len(u),'blocks':u.block.nunique()};continue
     A=np.c_[np.ones(len(u)),(u[x]-u[x].mean())/sd]
     y=(u[endpoint]-u[endpoint].mean())/u[endpoint].std(ddof=0)
     if np.linalg.cond(A)>1e6:
      r[key]={'status':'singular','n':len(u)};continue
     b=np.linalg.lstsq(A,y,rcond=None)[0];z=A*(y-A@b).to_numpy()[:,None];scores=pd.DataFrame(z).groupby(u.block.to_numpy()).sum().to_numpy()
     mm={'cols':['intercept']+x,'n':len(u),'blocks':len(scores),'xx':(A.T@A).tolist(),'xy':(A.T@y).tolist(),'meat':(scores.T@scores).tolist()}
     r[key]={'status':'fit','n':len(u),'blocks':len(scores),'coefficients':verify_m(mm)};m[key]=mm
 out.mkdir(exist_ok=True,parents=True)
 (out/'community_path.json').write_text(json.dumps({'results':r,'moments':m},indent=2,allow_nan=False))
 for k,v in r.items():
  if v['status']=='fit':
   fd=k.split('/')[2];print(k,v['n'],{x:round(a,3) for x,a in v['coefficients'][fd].items()})
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--private',type=pathlib.Path,required=True);ap.add_argument('--output',type=pathlib.Path,required=True);a=ap.parse_args();run(a.private,a.output)
