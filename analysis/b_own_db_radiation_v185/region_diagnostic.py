"""Equal-region descriptive climate contrast: single predictor, leave-one-region-out.
No claim of independent island-level inference from one observed island per region."""
import argparse,json,pathlib
import numpy as np,pandas as pd
from reduced_macro import pca,ENV,OBS,zz
def main(p,out):
 F=pd.read_csv(p/'v182_af_coded_pairs.csv.gz');C=pd.read_csv(p/'v185_region_context.csv.gz');r={}
 for prot,f in F.groupby('protocol'):
  a=f[['region']+ENV+OBS].drop_duplicates();pca(a,ENV,2,'env_pc');pca(a,OBS,1,'obs_pc')
  w=f.merge(a[['region','env_pc1','env_pc2','obs_pc1']],on='region',validate='many_to_one').merge(C[C.protocol.eq(prot)],on=['protocol','region','genus'],validate='many_to_one')
  w=w[w.feasible_width.gt(0)].dropna(subset=['excess_weighted','climate_union','env_pc1','env_pc2','obs_pc1','coverage','background_FD','worst_guild_retention','same_guild_backup'])
  # Aggregate response on fixed matched pairs and context across the represented
  # genera (not repeated for each pair).
  w['geo']=zz(w.excess_weighted);w['niche']=zz(np.log1p(w.climate_union/.01));w['contrast']=w.geo-w.niche
  y=w.groupby('region')[['geo','niche','contrast','env_pc1','env_pc2','obs_pc1']].mean()
  q=w.drop_duplicates(['region','genus']).groupby('region')[['coverage','background_FD','worst_guild_retention','same_guild_backup']].mean()
  a=y.join(q)
  for term in ['background_FD','worst_guild_retention','same_guild_backup']:
   for label,cc in [('unadjusted',[term]),('env2',[term,'env_pc1','env_pc2'])]:
    X=a[cc].to_numpy();X=(X-X.mean(axis=0))/X.std(axis=0);X=np.c_[np.ones(len(X)),X]
    if len(X)<=X.shape[1]+2 or np.linalg.matrix_rank(X)<X.shape[1]:continue
    for outcome in ['geo','niche','contrast']:
     Y=a[outcome].to_numpy();coef=np.linalg.lstsq(X,Y,rcond=None)[0];d=[]
     for j in range(len(X)):
      keep=np.arange(len(X))!=j
      if np.linalg.matrix_rank(X[keep])==X.shape[1]:d.append(float(np.linalg.lstsq(X[keep],Y[keep],rcond=None)[0][1]))
     r[f'{prot}/{term}/{label}/{outcome}']={'regions':len(X),'pair_rows':len(w),'blocks':w.block.nunique(),'beta':float(coef[1]),'loo':[min(d),max(d)],'xx':(X.T@X).tolist(),'xy':(X.T@Y).tolist()}
 (out/'region_diagnostic.json').write_text(json.dumps(r,indent=2,allow_nan=False))
 for k,v in r.items():
  if k.endswith('/contrast'):print(k,v['regions'],round(v['beta'],3),np.round(v['loo'],3),flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);v=a.parse_args();main(v.private,v.out)
