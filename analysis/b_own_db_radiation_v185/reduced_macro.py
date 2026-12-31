"""Predefined low-dimensional sensitivity; no result-selected covariate removal."""
import argparse,pathlib,sys,json,gzip
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v179'))
from fit import fit,eff
ENV=['area','outer_gap','inner_gap','within_relief','within_fragment','within_climate','abs_lat']
OBS=['effort','status_coverage','survey_coverage']
def pca(q,cols,k,prefix):
 mask=q[cols].notna().all(axis=1);x=q.loc[mask,cols].to_numpy(float);u=x.mean(axis=0);s=x.std(axis=0);assert (s>0).all()
 a=(x-u)/s;_,sing,v=np.linalg.svd(a,full_matrices=False)
 for i in range(k):
  if v[i,np.argmax(abs(v[i]))]<0:v[i]*=-1
  q[prefix+str(i+1)]=np.nan;q.loc[mask,prefix+str(i+1)]=a@v[i]
 return {'complete_regions':int(mask.sum()),'variance_explained':(sing[:k]**2/(sing**2).sum()).tolist(),'loadings':dict(zip(cols,v[:k].T.tolist()))}
def zz(x):
 return (x-x.mean())/x.std(ddof=0) if x.std(ddof=0)>1e-10 else np.nan
def main(p,out):
 D=pd.read_csv(p/'v182_af_coded_pairs.csv.gz');C=pd.read_csv(p/'v185_region_context.csv.gz')
 results={};moments={};pc={};assert len(D)==5424
 for prot,d in D.groupby('protocol'):
  # Fit PC axes on all fixed regions, before outcome and observed-support filtering.
  a=d[['region']+ENV+OBS].drop_duplicates();assert a.region.is_unique
  pc[prot]={'environment':pca(a,ENV,2,'env_pc'),'observation':pca(a,OBS,1,'obs_pc')}
  d=d.merge(a[['region','env_pc1','env_pc2','obs_pc1']],on='region',validate='many_to_one').merge(C[C.protocol.eq(prot)],on=['protocol','region','genus'],validate='many_to_one')
  for scope,w in [('one',d),('two',d[d.covered_islands.ge(2)])]:
   w=w[w.feasible_width.gt(0)].copy()
   # Same measured context, both backup axes, FD, coverage and degree.
   # Region-level geography/sampling summarized by outcome-independent PCA.
   core=['env_pc1','env_pc2','obs_pc1','tree_coverage','logage','coverage','bg_visitors','mean_degree','mean_focal_classified','background_FD','same_guild_backup','worst_guild_retention']
   for ax in ['flower_color_augmented','global_guild','climate_union']:
    base=list(dict.fromkeys(core+eff(ax)))
    for mode,cols,it in [('main',base,[]),('assurance',base+['assurance_rank','assurance_rank_n'],[('same_guild_backup','assurance_rank'),('worst_guild_retention','assurance_rank')])]:
     z=w.dropna(subset=cols+[ax,'excess_weighted']).copy()
     if len(z):
      z['geo']=zz(z.excess_weighted);z['niche']=zz(np.log1p(z[ax]/.01) if ax=='climate_union' else z[ax]);z['contrast']=z.geo-z.niche
     else:z['geo']=z['niche']=z['contrast']=np.nan
     for y in ['geo','niche','contrast']:
      name=f'{prot}/{scope}/{ax}/{mode}/{y}'
      m,r=fit(z,y,cols,it,mode='region',yscale=False);results[name]=r
      if m is not None:moments[name]=m
 rec={'attempted':len(results),'fitted':len(moments),'pca':pc,'models':results,'moments':moments}
 (out/'reduced.json').write_text(json.dumps(rec,indent=2,allow_nan=False,default=lambda x:x.item()))
 raw=gzip.compress(json.dumps(rec,separators=(',',':'),allow_nan=False,default=lambda x:x.item()).encode(),mtime=0)
 for i in range(0,len(raw),45000):(out/f'reduced.json.gz.part{i//45000:02d}').write_bytes(raw[i:i+45000])
 print('reduced',len(results),len(moments),flush=True)
 for k,v in results.items():
  if k.endswith('/contrast'):
   print(k,v['status'],v['n'],v['blocks'],v.get('condition'),{t:[round(h['beta'],3),round(h['lower'],3),round(h['upper'],3)] for t,h in v.get('coefficients',{}).items() if t in ['same_guild_backup','worst_guild_retention','background_FD','same_guild_backup:assurance_rank','worst_guild_retention:assurance_rank']},flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);v=a.parse_args();main(v.private,v.out)
