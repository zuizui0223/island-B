"""Paired endpoints: common-carrier regression, not separate p-value comparison.
Model gates and context aggregation match v226; no missing traits imputed."""
from pathlib import Path
import sys,json,gzip
import pandas as pd,numpy as np
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v227_owner'
for v in ['226','224','221','220','216']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from model226 import counts,backup,null_backup,Pools
from rates221 import geo_data
from model220 import fit,summary
from model227 import maps_data
M={};mom={};des={};dm={};counts0={}
def add(k,w,ys,xs,inter=[],within=False):
 q=w.dropna(subset=ys+xs).groupby(['block','origin','pair','i','j','genus'],as_index=False)[ys+xs].mean()
 r,m=fit(q,ys,xs,inter,'pair',within=within);M[k]=r
 if m:mom[k]=m
def desc(k,w,ys):
 w=w.dropna(subset=ys)
 if w.empty:return
 q=w.groupby(['block','pair','i','j','genus'],as_index=False)[ys].mean()
 an=summary(q,ys);an['rows']=len(w);des[k]=an
 ar=q.groupby(['block','pair'])[ys].mean().groupby('block').mean()
 dm[k]={y:{'n':len(ar),'sum':float(ar[y].sum()),'sum2':float(np.dot(ar[y],ar[y])),'positive':int((ar[y]>0).sum()),'target':an['values'][y]} for y in ys}
def focal():
 ge,_=geo_data();ge=ge.set_index('island_id');m=maps_data()
 l=pd.read_csv(P/'v224_owner/named224.csv.gz');p=Pools(l,['island_id'])
 z=pd.read_csv(P/'v216_owner/named216.csv.gz').merge(l[['island_id','species','visitor_key','guild']].drop_duplicates(),on=['island_id','species','visitor_key','guild'],how='inner')
 z=z[['island_id','study','species','genus','visitor_key','guild']].drop_duplicates();q=Pools(z,['island_id','study'])
 r=[]
 for mode,pool in [('pooled',p),('source_local',q)]:
  for k,pp in pool.profiles.items():
   i=k[0];g=ge.loc[i]
   for s,v in pp.items():
    gen=s.split()[0];ctx=pool.pool(k,(gen,))
    if ctx is None or len(v)>len(ctx['vis']):continue
    c=counts(v);d=len(v);bg=backup(c);n=null_backup(ctx['counts'],d)
    # observed guild diversity (Gini-Simpson) with singleton defined zero.
    div=float(1-np.sum(c*(c-1))/(d*(d-1))) if d>1 else 0.
    for typ,tt in m.items():
     if s not in tt:continue
     r.append(dict(context=mode,study=k[1] if len(k)==2 else 'pooled',trait_source=typ,af=tt[s],species=s,genus=gen,i=i,j=i,pair=i,block=g.archipelago,origin=g.ori,consensus=g.origin_gift=='oceanic' and g.origin_manual=='oceanic',degree=np.log1p(d),focal_backup=bg,focal_null=n,focal_excess=bg-n,focal_fd=div,fd=ctx['fd'],backup_excess=ctx['backup_excess'],pooldegree=ctx['pooldegree'],poolrich=ctx['poolrich'],area=g.area,outer=g.outer,frag250=g.frag250,het=g.het))
 return pd.DataFrame(r)
def main():
 a=pd.read_csv(O/'local_assays227.csv.gz');l=pd.read_csv(O/'assays_network227.csv.gz');p=pd.read_csv(O/'pairs227.csv.gz',low_memory=False);r=pd.read_csv(O/'rates227.csv.gz',low_memory=False)
 ff=focal();ff.to_csv(O/'focal227.csv.gz',index=False)
 # Primary source-independent species-level AF (Raz), with expanded/fruit/seed sensitivity.
 for (mode,typ),v in ff.groupby(['context','trait_source']):
  for ori,w in [('all',v),('consensus',v[v.consensus])]:
   k=f'focal/{mode}/{typ}/{ori}'
   # Equal study within species, then equal species within genus/island
   w=w.groupby(['block','origin','pair','i','j','genus','species'],as_index=False)[['af','degree','focal_backup','focal_excess','focal_fd','fd','backup_excess','pooldegree','poolrich','area','outer','frag250','het']].mean()
   for lab,q in [('all',w),('AF_low',w[w.af.le(.1)]),('AF_high',w[w.af.ge(.5)])]:
    desc(k+'/'+lab,q,['af','degree','focal_backup','focal_excess','focal_fd'])
   x=['af','fd','backup_excess','pooldegree','area','outer','frag250','het']
   add(k+'/degree',w,['degree'],x)
   add(k+'/degree_reduced',w,['degree'],['af','fd','backup_excess'])
   add(k+'/backup',w,['focal_excess','focal_fd'],x+['degree'],[('af','backup_excess')])
   add(k+'/backup_reduced',w,['focal_excess','focal_fd'],['af','fd','backup_excess','degree'],[('af','backup_excess')])
   add(k+'/backup_within_arch',w,['focal_excess','focal_fd'],['af','fd','backup_excess','degree'],[('af','backup_excess')],True)
 # Actual local experiments: separate exclusion from supplementation,
 # signed contrast normalized by max of two measured endpoints, retains reversals.
 for mode,v in [('no_network',a),*l.groupby('context')]:
  for comp,w in v.groupby('comparison'):
   for ori,z in [('all',w),('consensus',w[w.consensus])]:
    for endpoint,q in [('all_endpoints',z),('fruit',z[z.endpoint.isin(['exclusion_fruit','addition_FS'])])]:
     if q.empty:continue
     q=q.copy();q['pair']=q['i']=q['j']=q.island_id
     ys=['signed_gain']+(['absent','natural'] if comp=='auto_vs_open' and endpoint=='fruit' else ['natural','reference'] if comp!='auto_vs_open' and endpoint=='fruit' else [])
     raw=['signed_gain','af_raz','af_expanded','area','outer','frag250','het']+(['absent','natural'] if comp=='auto_vs_open' and endpoint=='fruit' else ['natural','reference'] if comp!='auto_vs_open' and endpoint=='fruit' else [])
     if mode!='no_network':raw+=['backup','backup_excess','fd','pooldegree','poolrich']
     # within publication and species, then across publications. All endpoint
     # pooled only after normalization, fruit controls absolute units.
     keys=['block','origin','pair','i','j','genus','species']
     q=q.groupby(keys+['study'],as_index=False)[raw].mean().groupby(keys,as_index=False)[raw].mean()
     k=f'assay/{mode}/{comp}/{ori}/{endpoint}';desc(k,q,ys)
     if mode=='no_network':
      add(k+'/af',q,ys,['af_raz','area','outer','frag250','het'])
      add(k+'/af_reduced',q,ys,['af_raz','outer'])
     else:
      xx=['backup_excess','fd','pooldegree','af_raz','area','outer','frag250','het']
      add(k+'/joint',q,ys,xx,[('af_raz','backup_excess')])
      add(k+'/reduced',q,ys,['backup_excess','fd','af_raz'],[('af_raz','backup_excess')])
      add(k+'/network_only',q,ys,['backup_excess','fd','pooldegree','area','outer','frag250','het'])
      add(k+'/network_only_reduced',q,ys,['backup_excess','fd','pooldegree'])
 # Pair endpoint comparison on SAME specimen pair, congener and source-local.
 for (scope,typ),v in p.groupby(['scope','trait_source']):
  if scope=='same_species':continue
  for origin,w in [('all',v),('consensus',v[v.consensus])]:
   for between,z in w.groupby('between'):
    z=z.copy();z['geo_endemic']=z.strict if not between else (z.strict*z.disjoint if 'disjoint' in z else z.strict)
    z['floral']=z.flower if scope=='congener' else z.color_symmetry
    k=f'pair/{scope}/{typ}/{origin}/'+('between' if between else 'within')
    desc(k,z,['af','idtv','gtv','comp'])
    for ys in [['geo_endemic','gtv','floral'],['gtv','floral'],['idtv','gtv','comp']]:
     xx=['af','backup_excess','fd','pooldegree','logage','degree','area','outer','frag250','het']+(['dist'] if between else [])
     tag=k+'/'+ys[0]+'_'+ys[-1]
     add(tag+'/full',z,ys,xx,[('af','backup_excess')])
     red=['af','backup_excess','fd','logage','degree']+(['dist'] if between else [])
     add(tag+'/reduced',z,ys,red,[('af','backup_excess')])
     add(tag+'/reduced_additive',z,ys,red)
 # All rate endpoints on identical lineage carrier. Strict branching density
 # NOT true speciation rate. The AF source/carrier and network observation mode
 # are explicitly varied; 100% eligible network islands in primary condition.
 for (context,typ,carrier,tree,gate,scale,panel),v in r.groupby(['context','trait_source','af_carrier','tree','gate','scale','panel']):
  if panel not in ['climate','flower','joint2']:continue
  if typ not in ['expanded','raz'] and (tree!='GBOTB' or gate!=1000 or carrier!='flora'):continue
  for ori,w in [('all',v),('consensus',v[v.consensus])]:
   for support,q in [('all_overlap',w),('complete',w[w.af_network_coverage.eq(1)]),('five',w[w.af_network_coverage.eq(1)&w.af_min.ge(5)])]:
    if support=='all_overlap' and scale=='island':continue
    if support=='five' and (typ!='expanded' or tree!='GBOTB' or gate!=1000):continue
    q=q.copy()
    q['strict_density']=np.log1p(q.strict_branch);q['climate_rate_BM']=np.log1p(q.clim_BM);q['climate_rate_OU10']=np.log1p(q.clim_OU10)
    q['flower_rate']=np.log1p(q.flower_change_per_time);q['guild_rate_BM']=np.log1p(q.guild_BM);q['guild_rate_OU10']=np.log1p(q.guild_OU10)
    q['logn']=np.log1p(q.n);q['logage']=np.log(q.age)
    for model in ['BM','OU10']:
     ys=['strict_density','climate_rate_'+model]+(['flower_rate'] if panel=='flower' else ['guild_rate_'+model] if panel=='joint2' else [])
     k=f'rates/{context}/{typ}/{carrier}/{tree}/{gate}/{scale}/{panel}/{ori}/{support}/{model}'
     red=['af','backup_excess','fd','pooldegree','area','frag250','het','logn']
     full=['af','backup_excess','fd','pooldegree','poolrich','area','outer','frag250','het','nearest','logn','logage','coverage']
     add(k+'/reduced',q,ys,red,[('af','backup_excess')])
     add(k+'/full',q,ys,full,[('af','backup_excess')])
     if scale=='island':add(k+'/within_arch',q,ys,red,[('af','backup_excess')],True)
     if model=='BM' and support=='complete':
      desc(k,q,ys+['af','backup_excess'])
      add(k+'/additive',q,ys,red)
 # Export all attempts, fit moments & descriptive moments; selected aggregate replay later.
 rec=json.loads((O/'receipt227.json').read_text());rec.update({'focal_rows':len(ff),'focal_species':ff.species.nunique(),'focal_islands':ff.i.nunique(),'focal_archipelagos':ff.block.nunique(),'focal_by_source':ff.groupby(['context','trait_source']).agg(rows=('species','size'),species=('species','nunique'),islands=('i','nunique'),archipelagos=('block','nunique')).reset_index().to_dict('records')})
 (O/'result227.json.gz').write_bytes(gzip.compress(json.dumps({'receipt':rec,'models':M,'moments':mom,'summaries':des,'descriptive_moments':dm},allow_nan=False,separators=(',',':')).encode(),mtime=0));print('fit',len(mom),'attempts',len(M),'descriptive',len(des),rec,flush=True)
if __name__=='__main__':main()
