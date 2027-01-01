"""Contrast absolute vs opportunity-normalized visitor morphology divergence.
Same pair carrier, 1D rarefied energy; scale by pooled log-trait SD. Also
matched common two-axis bee traits on local native plant profiles."""
import pathlib,sys,json,gzip
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v199'))
import join as j
from paired_excess import model
from flowers import get_traits
P=j.P;O=P/'v200_owner';K=['island_id','genus','block']
def main():
 r={};mom={};support={}
 def fit(k,d,y,t,focus,agg=True):
  d=d.dropna(subset=[y]+t).copy()
  if agg:d=d.groupby(K)[[y]+t].mean().reset_index()
  a,b=model(d,y,t,focus);r[k]=a
  if b is not None:mom[k]=b
 geo=pd.read_csv(P/'corrected_geo.csv',dtype={'island_id':str}).drop_duplicates('island_id').set_index('island_id');dist=geo.distance_to_continent_km.to_dict()
 e=pd.read_csv(P/'v199_owner/new_edges.csv.gz',dtype={'island_id':str});uk=set(e[e.provider.eq(j.ident('provider','DoPI'))].island_id)
 for mode in ['primary','bee_union']:
  for trait in ['tongue','itd']:
   d=pd.read_csv(O/f'{mode}_combined_{trait}_pairs.csv.gz');d=d[d.bee_fd.gt(1e-8)].copy()
   for m in [2,3]:
    y=f'energy{m}';w=d[d[y].notna()].copy();co=w[w.conspecific];ref={(a.island_id,a.genus,a.sa):getattr(a,y) for a in co.itertuples()}
    w=w[~w.conspecific].copy();w['anchor']=w.apply(lambda a:np.mean(v) if (v:=[ref[k] for k in [(a.island_id,a.genus,a.sa),(a.island_id,a.genus,a.sb)] if k in ref]) else np.nan,axis=1)
    w['anchor_diff']=w[y]-w.anchor
    w['no_DoPI']=w.island_id.map(lambda s:not bool(set(s.split('|'))&uk));w['far']=w.island_id.map(lambda s:min(dist.get(k,0) for k in s.split('|'))>=100)
    for name,x in [('all',w),('no_DoPI',w[w.no_DoPI]),('far_offshore',w[w.far])]:
     for kind,y in [('pool','excess'+str(m)),('anchor','anchor_diff')]:
      q=x.dropna(subset=[y]).copy();q['scaled']=q[y]/np.sqrt(q.bee_fd)
      tag=f'{mode}/{trait}/{m}/{name}/{kind}';support[tag]=dict(pairs=len(q),units=len(q[K].drop_duplicates()),island_pairs=q.island_id.nunique(),blocks=q.block.nunique(),genera=q.genus.nunique())
      for response in [y,'scaled']:
       fit(tag+'/'+response,q,response,['bee_fd','log_distance','pool_measured_log','morph_degree'],['bee_fd'])
       fit(tag+'/'+response+'/terrain',q,response,['bee_fd','log_distance','pool_measured_log','morph_degree','fragment','climate_heterogeneity'],['bee_fd'])
 # Local matching using precisely same bees for both axes.
 n,l,reg,_=j.network(P);l,reg=j.old_network(n,l,reg);v=pd.read_csv(P/'v199_owner/new_edges.csv.gz',dtype={'island_id':str},keep_default_na=False);l=pd.concat([l,v[l.columns]],ignore_index=True).drop_duplicates(['island_id','plant_key','visitor_key'])
 known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(reg.items()),columns=['visitor_key','guild'])]).drop_duplicates();known=known[~known.guild.isin(['unresolved',''])];known=known[~known.visitor_key.duplicated(keep=False)];reg=known.set_index('visitor_key').guild.to_dict()
 l=l[l.visitor_key.map(reg).isin(['bombus','non_bombus_bees'])].copy()
 t=pd.read_csv(P/'v195_owner/combined_species_traits.csv.gz').set_index('visitor_key')[['tongue','itd']].dropna();t=np.log(t[t.gt(0).all(axis=1)])
 l=l.merge(t,left_on='visitor_key',right_index=True,how='left',validate='many_to_one')
 local=[]
 for i,w in l.groupby('island_id'):
  for (s,g),q in w.groupby(['species','genus']):
   a=q[['visitor_key','tongue','itd']].drop_duplicates();b=a.dropna();z=w[w.genus.ne(g)][['visitor_key','tongue','itd']].drop_duplicates();p=z.dropna()
   if len(b)<2 or len(b)/len(a)<.5 or len(p)<3 or len(p)/len(z)<.3 or i not in geo.index:continue
   res=b[['tongue','itd']].mean()-p[['tongue','itd']].mean();local.append(dict(island_id=i,genus=g,species=s,block=geo.loc[i,'spatial_block'],tongue=res.tongue,itd=res.itd,log_degree=np.log1p(len(b)),log_pool=np.log1p(len(p)),bee_fd=p.tongue.var(ddof=1)))
 d=pd.DataFrame(local);d.to_csv(O/'local_joint_morph.csv.gz',index=False)
 F,fr=get_traits()
 e=pd.read_csv(O/'extra_flower_traits.csv.gz')
 for k,z in e.groupby('axis'):F[k]=z.set_index('species').value
 # fixed effects weighted alternating projections. Genus and island are crossed;
 # residualize y and continuous covariates with exactly the fit's island weights.
 def residualize(q,columns,groups):
  q=q.copy();wt=1/q.groupby('island_id').island_id.transform('size')
  for _ in range(100):
   old=q[columns].to_numpy().copy()
   for g in groups:
    for c in columns:
     mu=(q[c]*wt).groupby(q[g]).transform('sum')/wt.groupby(q[g]).transform('sum');q[c]-=mu
   if np.max(np.abs(q[columns].to_numpy()-old))<1e-10:break
  return q
 for tag in ['nhm_tube','literature_tube','nectar_daily_sugar','pollen_per_flower','canary_max_flower_length','flores_corolla_depth','flores_sugar_per_flower','hummingbird_effective_corolla']:
  x=F[tag];q=d[d.species.isin(x.index)].copy();q['flower']=np.log(q.species.map(x))
  for sub,z in [('all',q),('no_DoPI',q[~q.island_id.isin(uk)]),('far_offshore',q[q.island_id.map(dist).ge(100)])]:
   key=f'local/{tag}/{sub}';support[key]=dict(rows=len(z),species=z.species.nunique(),islands=z.island_id.nunique(),genera=z.genus.nunique(),blocks=z.block.nunique())
   if not len(z):continue
   for y,other in [('tongue','itd'),('itd','tongue')]:
    for spec,t in [('raw',['flower']),('other_morph',['flower',other,'log_degree','log_pool'])]:
     fit(key+'/'+y+'/'+spec,z,y,t,['flower',other],agg=False)
    cols=[y,'flower',other,'log_degree','log_pool']
    for spec,groups in [('island_FE',['island_id']),('island_genus_FE',['island_id','genus'])]:
     zz=z.dropna(subset=cols).copy()
     if not len(zz):continue
     zz=residualize(zz,cols,groups)
     fit(key+'/'+y+'/'+spec,zz,y,cols[1:],['flower',other],agg=False)
 # Joint flower geometry and nectar quantity on own measured species; distinguish resource & access.
 for tag in ['nhm_tube','literature_tube']:
  a=d[d.species.isin(F[tag].index)&d.species.isin(F['nectar_daily_sugar'].index)].copy();a['tube']=np.log(a.species.map(F[tag]));a['reward']=np.log(a.species.map(F['nectar_daily_sugar']))
  key='local_joint/'+tag;support[key]=dict(rows=len(a),species=a.species.nunique(),islands=a.island_id.nunique(),genera=a.genus.nunique(),blocks=a.block.nunique())
  for y,other in [('tongue','itd'),('itd','tongue')]:
   cols=[y,'tube','reward',other,'log_degree','log_pool'];fit(key+'/'+y,a,y,cols[1:],['tube','reward',other],agg=False)
   if len(a):
    zz=residualize(a,cols,['island_id','genus']);fit(key+'/'+y+'/FE',zz,y,cols[1:],['tube','reward',other],agg=False)
 o=dict(receipt={'local_joint_profiles':len(d),'local_joint_species':d.species.nunique(),'local_joint_islands':d.island_id.nunique()},support=support,results=r,moments=mom)
 (O/'scale_results.json.gz').write_bytes(gzip.compress(json.dumps(o,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0));print(o['receipt'],'fits',len(mom),flush=True)
if __name__=='__main__':main()
