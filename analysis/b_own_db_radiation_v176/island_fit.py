"""Supplementary occupied-island and bee-trait diversity tests; fixed pair roster."""
import argparse, pathlib, gzip, json
import pandas as pd
from fit import fit, BASE, ASS, eff, holm
def main(p,out):
 q=pd.read_csv(p/'v176_pairs.csv.gz'); w=pd.read_csv(p/'v176_island_context.csv.gz'); assert len(q)==len(w)==5424
 q=pd.concat([q,w],axis=1)
 r=json.loads(gzip.decompress((out/'results.json.gz').read_bytes())); receipt=json.loads((out/'receipt.json').read_text()); models={}
 def add(k,d,y,x,inter=(),z=True):
  x=list(dict.fromkeys(x)); m,v=fit(d,y,x,inter,z);r[k]=v
  if m is not None:models[k]=m
 axes=['flower_color','flower_color_augmented','flower_symmetry','flower_corolla_length_nhm','global_guild','global_identity','local_min1_guild']
 for prot,d in q.groupby('protocol'):
  for fd in ['FD_island','FD_projected','FD_local','FD_island_bee','FD_projected_bee','FD_local_bee']:
   par=fd.removesuffix('_bee')
   x=BASE+[fd,par+'_log_visitors',par+'_log_plants',par+'_classified',par+'_log_studies',ASS,ASS+'_n']
   if par=='FD_island':x+=['FD_island_coverage']
   if fd.endswith('_bee'):x += [fd+'_n',fd+'_frac']
   for ax in axes:
    if ax.startswith('local_min1'):e=['local_min1_log_min_partners','local_min1_log_max_partners','local_min1_log_studies','local_min1_classified']
    else:e=eff(ax)
    a=d.dropna(subset=[ax,'geo_jaccard']+x+e).copy()
    if len(a)<2 or a[ax].std(ddof=0)==0 or a.geo_jaccard.std(ddof=0)==0:continue
    a['contrast']=(a.geo_jaccard-a.geo_jaccard.mean())/a.geo_jaccard.std(ddof=0)-(a[ax]-a[ax].mean())/a[ax].std(ddof=0)
    if fd not in ['FD_projected','FD_local']:
     add(f'{prot}/{ax}/{fd}/disparity',a,ax,x+e+['geo_jaccard'],[('geo_jaccard',fd),('geo_jaccard',ASS)])
     add(f'{prot}/{ax}/{fd}/geo_minus_niche',a,'contrast',x+e,z=False)
    if ax in ['flower_color_augmented','global_guild','global_identity'] and not fd.endswith('_bee'):
     add(f'{prot}/{ax}/{fd}/joint_contrast',a,'contrast',x+e,[(ASS,fd)],z=False)
   if fd not in ['FD_projected','FD_local']:
    for ax in ['flower_color','flower_color_augmented']:
     add(f'{prot}/{ax}/global_guild/{fd}/coupling',d,'global_guild',x+eff('global_guild')+['geo_jaccard',ax],[(ax,fd),(ax,ASS)])
    add(f'{prot}/{fd}/geography',d,'geo_jaccard',x,[('within_fragment',fd),('within_fragment',ASS)])
 for k in models:
  if k.endswith('/joint_contrast'):
   prot,_,fd,_=k.split('/');ps={kk:r[kk]['coefficients'][ASS+':'+fd]['p'] for kk in models if kk.startswith(prot+'/') and kk.endswith('/'+fd+'/joint_contrast')}
   for kk,v in holm(ps).items():r[kk]['coefficients'][ASS+':'+fd]['holm']=v
 receipt['models']={'fitted':sum(v['status']=='fit' for v in r.values()),'attempted':len(r)}
 receipt['supplement']={'island_fd_rows':int(q.FD_island.notna().sum()),'min1_local_guild_rows':int(q.local_min1_guild.notna().sum()),'fitted':len(models),'exploratory':True}
 (out/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
 (out/'results.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':'),allow_nan=False).encode(),mtime=0))
 batch={};i=0
 for k,v in models.items():
  a={**batch,k:v}
  if len(gzip.compress(json.dumps(a,separators=(',',':')).encode(),mtime=0))>85000 and batch:
   (out/f'moments_supp_{i:02}.json.gz').write_bytes(gzip.compress(json.dumps(batch,separators=(',',':')).encode(),mtime=0));i+=1;batch={k:v}
  else:batch=a
 if batch:(out/f'moments_supp_{i:02}.json.gz').write_bytes(gzip.compress(json.dumps(batch,separators=(',',':')).encode(),mtime=0))
 print(receipt['models'], receipt['supplement'])
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--output',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.output)
