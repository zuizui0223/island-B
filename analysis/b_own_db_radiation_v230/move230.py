"""Absolute measured bee foraging range vs trait disparity; nonfocal context separate.
Movement is observed foraging distance from external publications, NOT overwater dispersal."""
from pathlib import Path
import sys,json,gzip
from functools import lru_cache
import pandas as pd,numpy as np
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v230_owner'
for v in ['228','220','224','221','226','216']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from model220 import fit,summary
from model228 import clean
def main():
 r=json.load(gzip.open(O/'result230.json.gz'));d=pd.read_csv(O/'pairs230.csv.gz',low_memory=False)
 key=['block','origin','pair','i','j','genus'];M=r['models'];mom=r['moments'];D=r['summaries'];DM=r['descriptive_moments']
 def ag(q,cols):
  return q.dropna(subset=cols).groupby(key+['sa','sb'],as_index=False)[cols].mean().groupby(key,as_index=False)[cols].mean()
 def add(tag,q,ys,xs,inter=[],within=False):
  a=ag(q,list(dict.fromkeys(ys+xs)));m,v=fit(a,ys,xs,inter,'pair',within);M[tag]=m
  if v:mom[tag]=v
 # Explicit null-mechanism decomposition on the same carrier and genuinely common controls.
 for fam in ['body','body_wing','bee_itd']:
  for ori,w in [('all',d),('oceanic',d[d.consensus])]:
   for scale,v in [('within',w[~w.between]),('between',w[w.between])]:
    for gate,q in [('degree1',v),('degree2',v[v.min_degree.ge(2)])]:
     q=q[(q.family==fam)&(q['mode']=='pooled')&q.age.le(20)&~q.conspecific&q.strict_known].copy()
     q['geo_status']=np.where(q.between,q.separate,q.strict).astype(float)
     xx=['geo_status','logage','degree','eligible_mass']+(['dist'] if scale=='between' else [])
     tag='/'.join(['null_decomp',fam,ori,scale,gate])
     add(tag+'/joint',q,['guild_tv','within','within_null','within_excess'],xx)
     add(tag+'/arch',q,['guild_tv','within','within_null','within_excess'],xx,within=True)
 l=pd.read_csv(P/'v224_owner/named224.csv.gz');z=pd.read_csv(P/'v216_owner/named216.csv.gz').merge(l[['island_id','species','visitor_key','guild']].drop_duplicates(),on=['island_id','species','visitor_key','guild'],how='inner')
 z=clean(z[['island_id','study','species','genus','visitor_key','guild']].drop_duplicates());p=l[['island_id','species','genus','visitor_key','guild']].drop_duplicates().assign(study='island_pooled')
 data={'pooled':p,'study':z}
 tabl={m:{k:v for k,v in w[w.guild.isin(['bombus','non_bombus_bees'])].groupby(['island_id','study'])} for m,w in data.items()}
 t=pd.read_csv(O/'traits230.csv.gz')
 tr={ax:dict(zip(q.key,q.log)) for ax,q in t.groupby('axis')}
 @lru_cache(None)
 def observed(mode,i,study,s,ax,context=False):
  w=tabl[mode].get((i,study))
  if w is None:return np.nan,0,0.
  w=w[~w.genus.isin(s.split('|'))] if context else w[w.species.eq(s)]
  u=w.visitor_key.unique();v=np.array([tr[ax][k] for k in u if k in tr[ax]])
  if not len(v) or (context and (len(v)<3 or w.genus.nunique()<3)):return np.nan,0,0.
  return float(v.mean()),len(v),len(v)/len(u)
 a=[]
 for x in d[d.family.isin(['direct_move_typical','direct_move_max'])].itertuples(index=False):
  ax='bee_move_typical' if x.family.endswith('typical') else 'bee_move_max'
  s=observed(x.mode,x.i,x.study,x.sa,ax);t0=observed(x.mode,x.j,x.study,x.sb,ax)
  c=observed(x.mode,x.i,x.study,x.genus,ax,True);e=observed(x.mode,x.j,x.study,x.genus,ax,True)
  a.append(dict(x._asdict(),mean_move=(s[0]+t0[0])/2,move_n=min(s[1],t0[1]),move_cov=min(s[2],t0[2]),move_context=(c[0]+e[0])/2,ctx_n=min(c[1],e[1]),ctx_cov=min(c[2],e[2])))
 a=pd.DataFrame(a);a.to_csv(O/'movement230.csv.gz',index=False)
 rec={}
 for (mode,fam),v in a.groupby(['mode','family']):
  rec[mode+'/'+fam]={'rows':len(v),'context_rows':int(v.move_context.notna().sum()),'direct_movement_ge2_both':int(v.move_n.ge(2).sum()),'context_islands':len(set(v.loc[v.move_context.notna(),'i'])|set(v.loc[v.move_context.notna(),'j'])),'context_archipelagos':v.loc[v.move_context.notna(),'block'].nunique()}
  for ori,w in [('all',v),('oceanic',v[v.consensus])]:
   for sc,z in [('within',w[~w.between]),('between',w[w.between])]:
    q=z[z.congener&~z.conspecific&z.strict_known].copy();q['geo_status']=np.where(q.between,q.separate,q.strict).astype(float)
    for gate,v in [('degree1',q),('degree2',q[q.min_degree.ge(2)])]:
     v=v[v.move_cov.ge(.5)].copy();tag='/'.join(['move_magnitude',mode,fam,ori,sc,gate])
     xx=['mean_move','logage','degree','frag250','het']+(['dist'] if sc=='between' else [])
     add(tag+'/focal',v,['geo_status','guild_tv','within'],xx)
     add(tag+'/focal_inter',v,['geo_status','guild_tv','within'],xx,[('mean_move','frag250')])
     xx=['move_context','logage','degree','frag250','het']+(['dist'] if sc=='between' else [])
     add(tag+'/nonfocal',v,['geo_status','guild_tv','within'],xx)
     add(tag+'/nonfocal_inter',v,['geo_status','guild_tv','within'],xx,[('move_context','frag250')])
 r['receipt'].update({'fit_models':len(mom),'attempts':len(M),'movement':rec})
 (O/'result230.json.gz').write_bytes(gzip.compress(json.dumps(r,allow_nan=False,separators=(',',':')).encode(),mtime=0));print('fits',len(mom),'attempts',len(M),rec,flush=True)
if __name__=='__main__':main()
