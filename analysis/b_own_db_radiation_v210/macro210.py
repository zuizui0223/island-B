"""Independent full-roster macro comparison of measured flower trait divergence
vs direct climate divergence, without requiring focal visitation observations.
Nonfocal measured pollination community is the explanatory opportunity.
Flower traits are functional proxies, not measured realized pollinator niche.
Observed focal visitor subsets retained separately. No extrapolated values."""
import sys,pathlib,itertools,collections,json,gzip
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v208'))
import species_pairs208 as v
P=v.P;O=P/'v210_owner';O.mkdir(exist_ok=True)
K=v.K
def carrier(n,l,reg):
 c,env,rec=v.climate(n)
 o=pd.read_csv(P/'v207_owner/origin_crosswalk.csv').dropna(subset=['archipelago','origin_manual']).set_index('island_id');o=o[o.archipelago.str.strip().ne('')]
 s=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
 s=s[s.origin_status.eq('native')&s.endemic_status.isin(['endemic','nonendemic'])][['island_id','species','endemic_status']].drop_duplicates()
 ranges=n.groupby('species').island_id.agg(set).to_dict()
 a=n.merge(s,on=['island_id','species'],validate='one_to_one');a['strict']=a.endemic_status.eq('endemic')&a.species.map(lambda s:len(ranges[s])==1)
 a=a.merge(c,on=['island_id','species'],validate='one_to_one');a['arch']=a.island_id.map(o.archipelago);a=a[a.arch.notna()]
 cx=v.pool_context(n,l,reg)
 # Standard v208 gate; relaxed gate requested as a coverage sensitivity only.
 # Same named visitor core and focal genus exclusion.
 cx['fd']=1-cx.pool_simp
 cx['context_standard']=cx.plants.ge(5)&cx.genera.ge(3)&cx.visitors.ge(8)&cx.links.ge(10)&cx.pool_classified.ge(.5)
 cx['context_minimal']=cx.plants.ge(3)&cx.genera.ge(2)&cx.visitors.ge(4)&cx.links.ge(5)&cx.pool_classified.ge(.5)
 cx=cx[cx.context_minimal].copy()
 b=v.context(n,v.portfolio(l,reg),3,2);cx=cx.merge(b[['island_id','genus','local_backup']],on=['island_id','genus'],how='left',validate='one_to_one')
 af=v.af_context(n,v.readtraits()['combined_bag_cross'],'af',5,3);cx['af']=pd.MultiIndex.from_frame(cx[['island_id','genus']]).map(af)
 geo=pd.read_csv(P/'v190_macro.csv.gz',low_memory=False);geo=geo[geo.panel.eq('full')][['island_id','genus','area','outer_gap','nearest_island','fragment','climate_heterogeneity','relief']]
 cx=cx.merge(geo,on=['island_id','genus'],how='left',validate='one_to_one').set_index(['island_id','genus'])
 # Frozen cross-island climate carrier (not selected on focal visitation).
 q=pd.read_csv(P/'v208_owner/pair_carrier.csv.gz',low_memory=False);q=q[~q.conspecific&q.climate_res.notna()].copy()
 q[['i','j']]=q.island_id.str.split('|',expand=True)
 q['between']=1
 cols=['fd','local_backup','af','pool_log_visitors','pool_classified','pool_coverage','area','outer_gap','nearest_island','fragment','climate_heterogeneity','relief']
 for t in cols:
  x=pd.Series(pd.MultiIndex.from_frame(q[['i','genus']]).map(cx[t]),index=q.index,dtype=float)
  y=pd.Series(pd.MultiIndex.from_frame(q[['j','genus']]).map(cx[t]),index=q.index,dtype=float)
  q[t]=(x+y)/2
 for t in ['context_standard','context_minimal']:
  q[t]=(pd.MultiIndex.from_frame(q[['i','genus']]).map(cx[t])==True)&(pd.MultiIndex.from_frame(q[['j','genus']]).map(cx[t])==True)
 for t in ['outer_gap','nearest_island']:q[t]=np.log1p(q[t].clip(lower=0))
 q=q[q.context_minimal].copy()
 rows=[]
 for (i,g),w in a.groupby(['island_id','genus']):
  if (i,g) not in cx.index or len(w)<2:continue
  cc=cx.loc[i,g];base=dict(island_id=i+'|'+i,i=i,j=i,genus=g,block=o.loc[i,'archipelago'],origin='oceanic' if o.loc[i,'origin_manual']=='oceanic' else 'continental',between=0,log_distance=0.,conspecific=False,disjoint=False,agreement=bool(o.loc[i,'origin_agree']==True),context_standard=bool(cc.context_standard),context_minimal=True)
  for t in cols:base[t]=cc[t]
  for t in ['outer_gap','nearest_island']:base[t]=np.log1p(max(base[t],0))
  for x,y in itertools.combinations(w.to_dict('records'),2):
   sa,sb=sorted([x['species'],y['species']])
   r=dict(base,sa=sa,sb=sb,strict=bool(x['strict'] and y['strict']),log_cells=np.log1p(min(x['n_cells'],y['n_cells'])),climate500=bool(x['strict500'] and y['strict500']))
   r['climate_res']=np.log1p(sum((x[e+'_res']-y[e+'_res'])**2 for e in env));r['climate']=np.log1p(sum((x[e]-y[e])**2 for e in env));rows.append(r)
 q=pd.concat([q,pd.DataFrame(rows)],ignore_index=True)
 F,_,_=v.src()
 keys=['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class','literature_tube','canary_non_alien_max_flower_length','flores_corolla_depth','hummingbird_effective_corolla','own_explicit_flower_length','own_explicit_tube']
 for k in keys:q[k]=v.gaps(q,*F[k])
 afs=v.readtraits()['combined_bag_cross'];q['focal_af']=(q.sa.map(afs)+q.sb.map(afs))/2
 q.to_csv(O/'macro_carrier.csv.gz',index=False)
 return q,keys,rec
def run():
 n,l,reg=v.load();q,keys,rec=carrier(n,l,reg);print('carrier',len(q),q.between.value_counts().to_dict(),flush=True)
 out={};mom={};sup={};desc={}
 def fit(key,z,ys,tt,focus,within=False):
  z=z.dropna(subset=ys+tt);sup[key]=v.support(z);a,b=v.fit_multi(z,ys,tt,focus,within=within);out[key]=a
  if b is not None:mom[key]=b
 for gate in ['standard','minimal']:
  w0=q[q['context_'+gate]]
  for origin in ['all','oceanic','continental']:
   w1=w0 if origin=='all' else w0[w0.origin.eq(origin)]
   for scope,z in [('distinct',w1),('strict',w1[w1.strict]),('disjoint',w1[w1.disjoint])]:
    for geom,w in [('within',z[z.between.eq(0)]),('between',z[z.between.eq(1)]),('both',z)]:
     if not len(w):continue
     for k in keys:
      y=w.dropna(subset=[k,'climate_res']).copy()
      if not len(y):continue
      tag=f'{gate}/{origin}/{scope}/{geom}/{k}'
      # Standardize *before* forming interaction at fixed pair carrier; terms
      # separately standardized by fit_multi. Same response rows throughout.
      y['fd_between']=(y.fd-y.fd.mean())*y.between
      y['fd_af']=(y.fd-y.fd.mean())*(y.af-y.af.mean())
      y['af_between']=(y.af-y.af.mean())*y.between
      y['focal_fd']=(y.fd-y.fd.mean())*(y.focal_af-y.focal_af.mean())
      base=['fd','pool_log_visitors','log_cells']+(['log_distance'] if geom=='between' else ['between','fd_between','log_distance'] if geom=='both' else [])
      gs=['fragment','climate_heterogeneity','outer_gap','nearest_island']
      focus=['fd','fd_between','af','fd_af','af_between','focal_af','focal_fd','local_backup']
      ys=[k,'climate_res'];sup[tag]=v.support(y)
      fit(tag+'/basic',y,ys,base,focus)
      fit(tag+'/geo',y,ys,base+gs,focus)
      # To isolate added-control effect, compare base on identical complete carrier.
      f=y.dropna(subset=ys+base+gs+['af','local_backup','fd_af'])
      fit(tag+'/af_common_base',f,ys,base+gs,focus)
      fit(tag+'/af_context',f,ys,base+gs+['af','local_backup','fd_af']+(['af_between'] if geom=='both' else []),focus)
      if gate=='standard' and scope=='distinct':
       fit(tag+'/focal_assurance',y,ys,base+gs+['focal_af','focal_fd'],focus)
       if geom=='both':
        # Direct within/between comparison among the same archipelago x genus.
        z0=y.dropna(subset=ys+base+gs).copy();z0=z0[z0.groupby(['block','genus']).between.transform('nunique').eq(2)].copy();z0['genus']=z0.genus+'@'+z0.block
        fit(tag+'/matched_geo',z0,ys,base+gs,focus,within=True)
       elif geom=='between':
        fit(tag+'/within_genus',y,ys,base+gs,focus,within=True)
 for gate in ['standard','minimal']:
  for origin in ['all','oceanic','continental']:
   x=q[q['context_'+gate]];x=x if origin=='all' else x[x.origin.eq(origin)]
   for b,w in [('within',x[x.between.eq(0)]),('between',x[x.between.eq(1)])]:
    desc[f'{gate}/{origin}/{b}']=v.support(w)
 r=dict(climate=rec,counts=desc,support=sup,results=out,moments=mom)
 (O/'macro_results.json.gz').write_bytes(gzip.compress(json.dumps(r,allow_nan=False,separators=(',',':')).encode(),mtime=0));print('models',len(mom),'attempts',len(out),flush=True)
if __name__=='__main__':run()
