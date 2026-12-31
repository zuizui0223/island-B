"""Fixed v176 pair roster; independent direct focal and contextual mating-system evidence."""
import argparse,pathlib,sys,json,gzip
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v176'))
from fit import fit,BASE,eff,holm
# preselected axes: flower color/visitor guild, non-floral climate and functional trait contrast
AXES=['flower_color','flower_color_augmented','global_guild','global_identity','climate_union','height_max','seed_mass_mean','structural_all']
CONT={'climate_union','height_max','seed_mass_mean','structural_all','flower_corolla_length_nhm','flower_petal_width_nhm'}
def run(p,out):
 q=pd.read_csv(p/'v177_pairs.csv.gz');assert len(q)==5424
 r={};mom={};families={}
 def add(k,d,y,x,inter=(),z=True,primary=None):
  x=list(dict.fromkeys(x));m,v=fit(d,y,x,inter,z);r[k]=v
  if m is not None:
   mom[k]=m
   if primary:
    family,term=primary
    if term in v['coefficients']:families.setdefault(family,[]).append([k,term])
 def direct_group(d,pred,kind):
  if pred not in d:return
  y=d.copy();return y
 def fdcov(fd):
  if fd=='none':return []
  return [fd,fd+'_log_visitors',fd+'_log_plants',fd+'_classified',fd+'_log_studies']+(['FD_island_coverage'] if fd=='FD_island' else [])
 def vcov(pred):
  if pred.startswith('ctx_'):return [pred,pred+'_n']
  if pred=='assurance_rank':return [pred,'assurance_rank_n']
  # observed means with at least one known endpoint; indicator of both
  n=pred.rsplit('_',1)[0]+'_n'
  return [pred,n] if pred.endswith('_obs') else [pred]
 def standardized_contrast(w,niche):
  if len(w)>1 and w[niche].std(ddof=0)>0 and w.geo_jaccard.std(ddof=0)>0:
   return (w.geo_jaccard-w.geo_jaccard.mean())/w.geo_jaccard.std(ddof=0)-(w[niche]-w[niche].mean())/w[niche].std(ddof=0)
  return np.nan
 def covars(axis):return eff(axis) if axis.startswith(('global','local','pollination')) else []
 for prot,d in q.groupby('protocol'):
  # A true measured trait when available: contextual genetic selfing;
  # actual focal autonomous reproduction uses observed endpoint(s) only.
  preds=['ctx_genetic_selfing','ctx_SC','f_SC_both','f_SC_obs','f_MS_selfing_both','f_AF_rank_both','f_AF_rank_obs','f_genetic_selfing_both','f_genetic_selfing_obs']
  for pred in preds:
   if pred not in d:continue
   if pred.startswith('f_') and d[pred].notna().sum()<70: fds=['none']
   elif pred=='ctx_genetic_selfing':fds=['FD_projected','FD_local','none']
   elif pred=='f_SC_both':fds=['none','FD_projected']
   elif pred in ['ctx_SC','f_SC_obs']:fds=['FD_projected']
   else:fds=['none']
   for fd in fds:
    base=BASE+vcov(pred)+fdcov(fd)
    # geography: controlling age already in BASE.
    key=f'{prot}/{pred}/{fd}/geography'
    add(key,d,'geo_jaccard',base,[(pred,'within_fragment')],primary=(f'{prot}/{pred}/{fd}/geo_effect',pred))
    for ax in (AXES if pred in ['ctx_genetic_selfing','f_SC_both'] and fd!='FD_local' else ['flower_color_augmented','global_guild','global_identity','climate_union']):
     if ax not in d:continue
     b=base+covars(ax)
     w=d.dropna(subset=[ax,'geo_jaccard']+b).copy()
     if len(w)<2:continue
     # Geographic separation on exact same support and same model; direct difference.
     w['niche']=np.log1p(w[ax]/.01) if ax in CONT else w[ax]
     w['contrast']=standardized_contrast(w,'niche')
     add(f'{prot}/{pred}/{fd}/{ax}/raw_disparity',w,'niche',b+['geo_jaccard'],[('geo_jaccard',pred)])
     add(f'{prot}/{pred}/{fd}/{ax}/geo_minus_niche',w,'contrast',b,z=False,primary=(f'{prot}/{pred}/{fd}/contrast',pred))
     if ax in CONT and pred in ['ctx_genetic_selfing','f_SC_both','f_AF_rank_obs'] and fd in ['none','FD_projected']:
      for mode,den in [('BM',w.patristic),('OU10',-np.expm1(-np.log(2)/10*w.patristic)/(np.log(2)/10))]:
       w['rate']=np.log1p(w[ax]/den/.01)
       w['contrast']=standardized_contrast(w,'rate')
       add(f'{prot}/{pred}/{fd}/{ax}/{mode}_contrast',w,'contrast',b,z=False,primary=(f'{prot}/{pred}/{fd}/{mode}_contrast',pred))
     if ax in ['flower_color_augmented','global_guild','global_identity'] and fd!='none' and pred in ['ctx_genetic_selfing','f_SC_both','f_SC_obs']:
      w['contrast']=standardized_contrast(w,'niche')
      add(f'{prot}/{pred}/{fd}/{ax}/joint_contrast',w,'contrast',b,[(pred,fd)],z=False)
    for color in ['flower_color','flower_color_augmented']:
     for niche in (['global_guild','global_identity','global_strict_guild'] if pred=='ctx_genetic_selfing' and fd=='FD_projected' else ['global_guild']):
      b=base+['geo_jaccard',color]+covars(niche)
      inter=[(color,pred)]+([(color,fd)] if fd!='none' else [])
      k=f'{prot}/{pred}/{fd}/{color}/{niche}/coupling'
      add(k,d,niche,b,inter,primary=(f'{prot}/{pred}/{fd}/coupling',color+':'+pred))
   # Joint analysis: predicted association from actual focal trait over and above context.
   if pred in ['f_SC_both','f_AF_rank_obs','ctx_genetic_selfing']:
    for ctx in ['assurance_rank','ctx_genetic_selfing']:
     if ctx==pred or ctx not in d:continue
     fd='FD_projected';b=BASE+vcov(pred)+vcov(ctx)+fdcov(fd)
     for ax in ['flower_color_augmented','global_guild','global_identity','climate_union']:
      if ax not in d:continue
      x=b+covars(ax);w=d.dropna(subset=[ax,'geo_jaccard']+x).copy();w['niche']=np.log1p(w[ax]/.01) if ax in CONT else w[ax];w['contrast']=standardized_contrast(w,'niche')
      add(f'{prot}/{pred}/{ctx}/{ax}/mutual_contrast',w,'contrast',x,z=False)
     for color in ['flower_color','flower_color_augmented']:
      add(f'{prot}/{pred}/{ctx}/{color}/mutual_coupling',d,'global_guild',b+['geo_jaccard',color]+covars('global_guild'),[(color,pred),(color,ctx),(color,fd)])
 # Explicit paired same-support color–partner confirmation with age stratification;
 # age slopes are present as covariates, not opportunity to select new samples.
 for fam,items in families.items():
  ps={k:r[k]['coefficients'][t]['p'] for k,t in items}
  for k,pval in holm(ps).items():
   t=next(t for x,t in items if x==k);r[k]['coefficients'][t]['holm']=pval
 out.mkdir(exist_ok=True,parents=True)
 rec=json.loads((p/'v177_focal_receipt.json').read_text())
 rec['roster']={prot:{'total':len(d),'disjoint':int(d.disjoint.sum())} for prot,d in q.groupby('protocol')}
 rec['models']={'fitted':len(mom),'attempted':len(r)};rec['holm_families']=families
 (out/'receipt.json').write_text(json.dumps(rec,indent=2,allow_nan=False))
 def shard(obj,prefix):
  i=0;b={}
  def save(): (out/f'{prefix}_{i:03}.json.gz').write_bytes(gzip.compress(json.dumps(b,separators=(',',':'),allow_nan=False).encode(),mtime=0))
  for k,v in obj.items():
   a={**b,k:v}
   if b and len(gzip.compress(json.dumps(a,separators=(',',':'),allow_nan=False).encode()))>82000:save();i+=1;b={k:v}
   else:b=a
  if b:save()
 shard(mom,'moments');shard(r,'results')
 print('Fitted',len(mom),'attempted',len(r),flush=True)
 for k,v in r.items():
  if v['status']!='fit':continue
  if ('/coupling' in k or '/geo_minus_niche' in k or '/geography' in k or '/mutual_coupling' in k) and any(s in k for s in ['ctx_genetic_selfing','f_SC_both','f_SC_obs','f_AF_rank_obs']):
   pred=k.split('/')[1];c=v['coefficients'];terms=[x for x in c if x==pred or x.endswith(':'+pred)]
   print(k,v['n'],v['unique_pairs'],{t:{a:round(c[t][a],3) for a in ['beta','lower','upper','p','holm'] if a in c[t]} for t in terms},flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--output',type=pathlib.Path,required=True);v=a.parse_args();run(v.private,v.output)
