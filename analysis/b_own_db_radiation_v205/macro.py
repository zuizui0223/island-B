"""B-only macro analysis, frozen own native and climatic outcome carrier.
Refresh nonfocal context using v202 visits; exact same outcome row in each fit.
Richness (endemic/nonendemic/total), composition, climate, floral disparity
and sampled splitting/time-scaled niche scores are distinct endpoints.
No estimate of historical proliferation from extant counts.
"""
import pathlib,sys,json,gzip
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v202'))
from integrate202 import load,P
sys.path.insert(0,str(R/'b_own_db_radiation_v197'))
from fit_multi import fit,stats
from pool import pool_context,portfolio,context,K,GEO
from matched_refresh import adequate
from observed_niche import build
O=P/'v205_owner';O.mkdir(exist_ok=True)
KEY=['panel']+K
F='pool_fd';B='local_backup';A='af'
RAW=['pool_log_visitors','pool_log_studies','pool_classified','pool_coverage','local_log_degree','local_coverage','coverage']
RED=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','pool_log_visitors','local_log_degree','local_coverage','coverage']
DEMO=['endemic_log','native_log','nonendemic_log','endemic_odds']
def prepare():
 n,l,reg=load()
 assert len(l[['island_id','plant_key','visitor_key']].drop_duplicates())==20353
 c=pool_context(n,l,reg);a=context(n,portfolio(l,reg),3,2)
 old=pd.read_csv(P/'v194_owner/private_macro.csv.gz',low_memory=False,dtype={'island_id':str})
 old['old_fd']=old.pool_fd;old['old_backup']=old.local_backup
 for k in ['plants','genera','visitors','links','pool_classified','local_nprofiles','local_ngenera']+RAW:
  old['old_'+k]=old[k]
 replace=(set(c.columns)|set(a.columns))-set(K)
 z=old.drop(columns=[k for k in replace if k in old]).merge(c,on=K,how='left',validate='many_to_one').merge(a,on=K,how='left',validate='many_to_one')
 assert z[KEY+['n_species','endemic_n','climate','floral','split_density','BM','OU']].equals(old[KEY+['n_species','endemic_n','climate','floral','split_density','BM','OU']])
 z['pool_fd']=1-z.pool_simp;z['equalgenus_fd']=1-z.pool_equal_simp
 z['native_log']=np.log1p(z.n_species);z['nonendemic_log']=np.log1p(z.n_species-z.endemic_n)
 z['endemic_odds']=np.log((z.endemic_n+.5)/(z.n_species-z.endemic_n+.5))
 z['strict_portfolio']=z.local_nprofiles.ge(np.log1p(10)-1e-9)&z.local_ngenera.ge(np.log1p(5)-1e-9)
 z['old_strict_portfolio']=z.old_local_nprofiles.ge(np.log1p(10)-1e-9)&z.old_local_ngenera.ge(np.log1p(5)-1e-9)
 # Measured assay summaries, each independent of local network focal genus.
 # Continuous values v203 include species-level inferred locality projection;
 # retain each experiment type separately, never combine SC with autonomy.
 def af(s,name):
  a=n.merge(s.rename('v'),left_on='species',right_index=True,validate='many_to_one')
  g=a.groupby(K).v.agg(['sum','size','mean']).reset_index()
  t=g.groupby('island_id').agg(total=('sum','sum'),count=('size','sum'),ng=('genus','size'),g_sum=('mean','sum'))
  w=n[K].drop_duplicates().merge(t,on='island_id').merge(g,on=K,how='left',validate='one_to_one')
  c=w['count']-w['size'].fillna(0);ng=w.ng-w['size'].notna().astype(int)
  w[name]=(w.total-w['sum'].fillna(0))/c.where(c>0)
  w[name+'_equal']=(w.g_sum-w['mean'].fillna(0))/ng.where(ng>0)
  w[name+'_n']=np.log1p(c);w.loc[(c<5)|(ng<3),[name,name+'_equal']]=np.nan
  return w[K+[name,name+'_equal',name+'_n']]
 sources={'expanded_af':P/'v203_owner/combined_bag_cross_species.csv.gz','prior_af':P/'v197_owner/autofertility_species.csv.gz','exclusion':P/'v197_owner/exclusion_open_species.csv.gz','deficit':P/'v197_owner/pollen_deficit_species.csv.gz'}
 Ts={};receipts={}
 for k,f in sources.items():
  t=pd.read_csv(f).drop_duplicates('species').set_index('species').value;Ts[k]=t
  w=af(t,k);z=z.merge(w,on=K,how='left',validate='many_to_one')
  receipts[k]={'species':len(t),'native_species':int(t.index.isin(n.species).sum()),'context_islands':int(w.loc[w[k].notna(),'island_id'].nunique())}
 # Identical measured species to distinguish assay endpoints and estimate change in source support.
 common=Ts['expanded_af'].index.intersection(Ts['prior_af'].index)
 for k in ['expanded_af','prior_af']:
  v=af(Ts[k].loc[common],k+'_matched');z=z.merge(v,on=K,how='left',validate='many_to_one')
 assert z.expanded_af_matched.notna().equals(z.prior_af_matched.notna())
 # actual remoteness metric, not geological oceanic origin.
 geo=pd.read_csv(P/'corrected_geo.csv',usecols=['island_id','distance_to_continent_km','island_latitude'])
 assert not geo.island_id.duplicated().any()
 z=z.merge(geo,on='island_id',how='left',validate='many_to_one')
 # Effective morphology size axis independent of guild counts; use only
 # recorded bee ITD, no estimated tongue. Compute nonfocal distinct identities.
 tr=pd.read_csv(P/'v202_owner/recorded_bee_itd_traits.csv.gz').drop_duplicates('visitor_key').set_index('visitor_key').value
 x=np.log(tr[tr.gt(0)]);x=(x-x.mean())/x.std(ddof=0)
 r=[]
 bees=l[l.visitor_key.map(reg).isin(['bombus','non_bombus_bees'])]
 for i,w in bees.groupby('island_id'):
  a=w[['genus','visitor_key']].drop_duplicates();nvs=set(a.visitor_key);freq=a.groupby('visitor_key').genus.nunique();exclusive=a[a.visitor_key.map(freq).eq(1)].groupby('genus').visitor_key.agg(set).to_dict()
  for g in n[n.island_id.eq(i)].genus.unique():
   vis=nvs-exclusive.get(g,set());v=x.reindex(list(vis)).dropna()
   r.append(dict(island_id=i,genus=g,itd_n=len(v),itd_cov=len(v)/max(1,len(vis)),itd_fd=float(2*v.var(ddof=1)) if len(v)>=3 else np.nan,itd_mean=float(v.mean()) if len(v) else np.nan))
 z=z.merge(pd.DataFrame(r),on=K,how='left',validate='many_to_one')
 z.to_csv(O/'macro_carrier.csv.gz',index=False)
 receipt={'native_species':n.species.nunique(),'native_islands':n.island_id.nunique(),'native_incidences':len(n),'observed_links':len(l),'observed_islands':l.island_id.nunique(),'assays':receipts,'itd_species':len(tr),'itd_network_visitors':int(bees.visitor_key[bees.visitor_key.isin(tr.index)].nunique()),'old_new_frozen_rows':len(z)}
 print('prepared',receipt,flush=True)
 return z,n,l,reg,receipt
def sel(z,lev):
 x=z[adequate(z,lev)].copy()
 if lev=='strict':x=x[x.strict_portfolio]
 return x
def eligible(q,y,t):
 return q.dropna(subset=y+t).copy()
def summarize(vals):
 return dict(fits=len(vals),negative=sum(x<0 for x in vals),positive=sum(x>0 for x in vals),minimum=min(vals) if vals else None,maximum=max(vals) if vals else None)
def main():
 z,n,l,reg,receipt=prepare()
 results={};mom={};sensitivity={};panel_support={}
 def add(tag,q,y,t,inter,focus,delete=False):
  q=eligible(q,y,t);r,m=fit(q,y,t,inter,focus)
  results[tag]=r
  if m is not None:mom[tag]=m
  if delete and m is not None:
   # True omitting each regional block: recalculate weights, standardization
   # and genus FE on remaining rows (not merely delete fixed residuals).
   vv={}
   for block in q.block.unique():
    s,v=fit(q[q.block.ne(block)],y,t,inter,focus)
    if s['status']!='fit':continue
    for f in focus:
     for y0,c in s['coefficients'].get(f,{}).items():vv.setdefault(f+'|'+y0,[]).append(c['beta'])
   sensitivity[tag]={'total_blocks':int(q.block.nunique()),'coefficients':{k:summarize(v) for k,v in vv.items()}}
 for lev in ['moderate','strict']:
  for panel in ['full','climate','dated','color_augmented','form_augmented','symmetry_augmented']:
   w=sel(z[z.panel.eq(panel)],lev)
   y=DEMO+([] if panel=='full' else ['climate_log'])+(['split_density','BM','OU'] if panel=='dated' else [])+(['floral'] if panel.endswith('augmented') else [])
   G=GEO+RAW+([] if panel=='full' else ['mean_cells']);R=RED+([] if panel=='full' else ['mean_cells'])
   # Same complete cases for full vs reduced, species-count comparison and FD alternative.
   w=eligible(w,y,G+[F,B]);tag=f'{lev}/{panel}'
   panel_support[tag]={'rows':len(w),'islands':w.island_id.nunique(),'genera':w.genus.nunique(),'blocks':w.block.nunique(),'endemic_rows':int(w.endemic_n.sum()),'species_rows':int(w.n_species.sum())}
   for spec,c in [('full',G),('reduced',R)]:
    add(tag+'/'+spec+'/joint',w,y,c+[F,B],[],[F,B,'outer_gap','fragment','climate_heterogeneity'],delete=(panel=='climate' and spec=='full'))
    add(tag+'/'+spec+'/interaction',w,y,c+[F,B],[(F,B)],[F,B,F+':'+B],delete=False)
    if panel!='full':
     # Composition + niche conditional on identical sampled resident richness;
     # exclude native_log because it is deterministically log_n related.
     yy=[i for i in y if i!='native_log']
     add(tag+'/'+spec+'/size_conditioned',w,yy,c+[F,B,'log_n'],[],[F,B,'log_n'])
   # Equal-genus FD is a distinct measure; same carrier.
   add(tag+'/equal_genus_fd',w,y,G+['equalgenus_fd',B],[],['equalgenus_fd',B])
   # Strict comparison to old network: use shared eligibility, swap observed
   # fields together, same species/rows. Change in estimates not replication.
   if panel in ['full','climate','dated']:
    minp,ming,minv,minl=(10,5,10,20) if lev=='strict' else (5,3,8,10)
    q=w[w.old_plants.ge(minp)&w.old_genera.ge(ming)&w.old_visitors.ge(minv)&w.old_links.ge(minl)&w.old_pool_classified.ge(.5)]
    if lev=='strict':q=q[q.old_strict_portfolio]
    oldcontrols=['old_'+c if c in RAW else c for c in G]
    q=eligible(q,y,oldcontrols+['old_fd','old_backup'])
    add(tag+'/old_common',q,y,oldcontrols+['old_fd','old_backup'],[],['old_fd','old_backup'])
    add(tag+'/new_common',q,y,G+[F,B],[],[F,B])
   for a in ['expanded_af','prior_af','expanded_af_matched','prior_af_matched','exclusion','deficit']:
    q=eligible(w,y,G+[F,B,a,a+'_n'])
    for spec,c in [('full',G),('reduced',R)]:
     terms=c+[F,B,a,a+'_n']
     focus=[F,B,a,F+':'+B,F+':'+a,a+':fragment']
     add(tag+'/'+a+'/'+spec,q,y,terms,[(F,B),(F,a),(a,'fragment')],focus,delete=(panel=='climate' and a=='expanded_af' and spec=='full'))
   # Remoteness, hemispheric checks and measured body-size vs guild breadth.
   if panel in ['full','climate','dated']:
    add(tag+'/remote100',w[w.distance_to_continent_km.ge(100)],y,R+[F,B],[],[F,B])
    for he,mask in [('north',w.island_latitude.ge(0)),('south',w.island_latitude.lt(0))]:
     add(tag+'/'+he,w[mask],y,R+[F,B],[],[F,B])
    for cut in [.3,.5]:
     v=w[w.itd_n.ge(3)&w.itd_cov.ge(cut)]
     c=R+['itd_cov','itd_n','itd_mean']
     for spec,ff in [('guild', [F,B]),('itd',['itd_fd',B]),('joint',[F,'itd_fd',B])]:
      q=eligible(v,y,c+[F,B,'itd_fd'])
      add(tag+f'/itd{cut}/'+spec,q,y,c+ff,[],ff)
  print(lev,'completed',len(results),len(mom),flush=True)
 # Realized observed visitor response from same native plants in each
 # genus-island set, not substitute macro climate panel's different species.
 stat=pd.read_csv(P/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
 stat=stat[stat.origin_status.eq('native')&stat.endemic_status.isin(['endemic','nonendemic'])].copy();stat['endemic']=stat.endemic_status.eq('endemic')
 stat=stat[['island_id','species','endemic']].drop_duplicates().merge(n[['island_id','species']],on=['island_id','species'],validate='one_to_one')
 base=z[z.panel.eq('full')].drop(columns=['n_species','endemic_n','endemic_log','native_log','nonendemic_log','endemic_odds','log_n','coverage'])
 for m in [1,2,3]:
  q,r=build(l,reg,stat,m,2)
  receipt[f'visitor_m{m}']=r
  if not len(q):continue
  q=q.merge(base,on=K,how='inner',validate='one_to_one')
  q['coverage']=q.n_species/q.native_n;q['native_log']=np.log1p(q.n_species);q['nonendemic_log']=np.log1p(q.n_species-q.endemic_n);q['endemic_odds']=np.log((q.endemic_n+.5)/(q.n_species-q.endemic_n+.5))
  y=DEMO+['visitor_identity_disparity','visitor_guild_disparity']
  q.to_csv(O/f'visitor_m{m}.csv.gz',index=False)
  for lev in ['moderate','strict']:
   w=sel(q,lev);G=GEO+RAW+['target_log_degree','target_log_studies','target_classified']
   R=RED+['target_log_degree'];w=eligible(w,y,G+[F,B])
   for spec,c in [('full',G),('reduced',R)]:
    tag=f'visitor_m{m}/{lev}/{spec}'
    add(tag+'/joint',w,y,c+[F,B],[],[F,B])
    add(tag+'/size_conditioned',w,[i for i in y if i!='native_log'],c+[F,B,'log_n'],[],[F,B])
    for a in ['expanded_af','prior_af']:
     add(tag+'/'+a,w,y,c+[F,B,a,a+'_n'],[(F,a),(F,B)],[F,B,a,F+':'+a,F+':'+B])
 d=dict(receipt=receipt,panel_support=panel_support,sensitivity=sensitivity,results=results,moments=mom)
 (O/'macro_results.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('COMPLETE',len(results),len(mom),flush=True)
 for k,v in results.items():
  if ('/climate/full/joint' in k or '/climate/full/size_conditioned' in k or '/climate/expanded_af/full' in k or '/full/full/joint' in k) and v['status']=='fit':
   print(k,v['support'],{f:{y:r for y,r in a.items() if y in ['endemic_log','climate_log','endemic_odds','nonendemic_log','endemic_log_minus_climate_log']} for f,a in v['coefficients'].items() if f in [F,B,'expanded_af',F+':expanded_af','expanded_af:fragment']},flush=True)
if __name__=='__main__':main()
