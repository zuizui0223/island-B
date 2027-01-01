"""Frozen v208 same-archipelago cross-island congener carrier; positive
observations only. Whole-guild and bee-only diversity are separate estimands.
Compare observed bee identity change with nonfocal island pool turnover."""
import pathlib,sys,json,gzip,collections
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v209'));import geography209 as g
from integrate213 import baseline,P,O,K,registry
v=g.v
def profiles(l,bee=False):
 if bee:l=l[l.guild.isin(['bombus','non_bombus_bees'])]
 return {k:(set(x.visitor_key),x.drop_duplicates('visitor_key').guild.value_counts(normalize=True).to_dict()) for k,x in l.groupby(['island_id','species'])}
def ctx(n,l,reg):
 x=v.pool_context(n,l,reg);x=x[x.plants.ge(5)&x.genera.ge(3)&x.visitors.ge(8)&x.links.ge(10)&x.pool_classified.ge(.5)].copy();x['fd']=1-x.pool_simp
 return x.set_index(['island_id','genus'])[['fd','pool_log_visitors']].to_dict('index')
def bee_pools(l):
 x=l[l.guild.isin(['bombus','non_bombus_bees'])][['island_id','genus','visitor_key']].drop_duplicates()
 allp={i:set(t.visitor_key) for i,t in x.groupby('island_id')}
 exc=x[x.groupby(['island_id','visitor_key']).genus.transform('nunique').eq(1)]
 drop={k:set(t.visitor_key) for k,t in exc.groupby(['island_id','genus'])}
 return lambda i,ge:allp.get(i,set())-drop.get((i,ge),set())
def jac(a,b):return 1-len(a&b)/len(a|b) if a and b else np.nan
def main():
 n,l,reg=baseline();whole=pd.read_csv(O/'whole_edges.csv.gz',keep_default_na=False);bee=pd.read_csv(O/'bee_edges.csv.gz',keep_default_na=False)
 full=pd.concat([l,whole],ignore_index=True).drop_duplicates(K);br=pd.concat([full,bee],ignore_index=True).drop_duplicates(K)
 oldp=profiles(l);newp=profiles(full);oldb=profiles(l,True);newb=profiles(br,True)
 co=ctx(n,l,reg);cn=ctx(n,full,registry(full,reg));bp=bee_pools(br)
 q=pd.read_csv(P/'v208_owner/pair_carrier.csv.gz',low_memory=False);q[['ia','ib']]=q.island_id.str.split('|',expand=True)
 # Refresh independent context and fixed geographical covariates.
 geo=pd.read_csv(P/'v190_macro.csv.gz',low_memory=False);geo=geo[geo.panel.eq('full')][['island_id','genus','area','fragment','climate_heterogeneity','outer_gap','nearest_island']].drop_duplicates(['island_id','genus']).set_index(['island_id','genus']).to_dict('index')
 cols=['area','fragment','climate_heterogeneity','outer_gap','nearest_island']
 rows=[]
 for z in q.itertuples(index=False):
  a,b=(z.ia,z.sa),(z.ib,z.sb);a0,b0=(z.ia,z.genus),(z.ib,z.genus);d={}
  for tag,p in [('old_whole',oldp),('new_whole',newp),('old_bee',oldb),('new_bee',newb)]:
   if a in p and b in p:
    aa,h=p[a];bb,k=p[b];d[tag+'_degree']=min(len(aa),len(bb));d[tag+'_guild']=g.js(h,k);d[tag+'_identity']=jac(aa,bb)
  for tag,c in [('old',co),('new',cn)]:
   if a0 in c and b0 in c:
    for k in ['fd','pool_log_visitors']:d[tag+'_'+k]=(c[a0][k]+c[b0][k])/2
  if a0 in geo and b0 in geo:
   for k in cols:d['new_'+k]=(geo[a0][k]+geo[b0][k])/2
  aa,bb=bp(z.ia,z.genus),bp(z.ib,z.genus)
  if min(len(aa),len(bb))>=5 and 'new_bee_identity' in d:
   d['bee_pool_turnover']=jac(aa,bb);d['bee_excess']=d['new_bee_identity']-d['bee_pool_turnover']
  rows.append(d)
 q=pd.concat([q,pd.DataFrame(rows)],axis=1)
 for x in ['old_whole','new_whole','old_bee','new_bee']:q[x+'_logdegree']=np.log1p(q[x+'_degree'])
 for x in ['outer_gap','nearest_island']:q['new_'+x]=np.log1p(q['new_'+x].clip(lower=0))
 q.to_csv(O/'paired.csv.gz',index=False)
 results={};mom={};support={};cov={}
 def fit(key,w,outs,terms):
  w=w.dropna(subset=outs+terms);support[key]=v.support(w);a,b=v.fit_multi(w,outs,terms,['new_fd','old_fd','bee_pool_turnover','new_fragment','new_climate_heterogeneity']);results[key]=a
  if b is not None:mom[key]=b
 for name,u in [('all',q),('oceanic',q[q.origin.eq('oceanic')]),('continental',q[q.origin.eq('continental')])]:
  for scope,w in [('distinct',u[~u.conspecific]),('strict',u[u.strict]),('conspecific',u[u.conspecific]),('molecular',u[u.phylo_strict.eq(True)])]:
   for m in [1,2,3]:
    ckey=f'{name}/{scope}/m{m}';cov[ckey]={}
    for tag in ['old_whole','new_whole','old_bee','new_bee']:
     x=w[w[tag+'_degree'].ge(m)];cov[ckey][tag]=v.support(x);cov[ckey][tag+'_climate']=v.support(x.dropna(subset=['climate_res']))
    for tag in ['old_whole','new_whole','new_bee']:
     x=w[w[tag+'_degree'].ge(m)];y=tag+('_identity' if tag=='new_bee' else '_guild')
     t=['new_fd','new_pool_log_visitors',tag+'_logdegree','log_distance','log_cells']
     fit(ckey+'/'+tag+'/simple',x,[y,'climate_res'],['new_fd'])
     fit(ckey+'/'+tag+'/adjusted',x,[y,'climate_res'],t)
     fit(ckey+'/'+tag+'/geo',x,[y,'climate_res'],t+['new_fragment','new_climate_heterogeneity','new_area','new_outer_gap'])
     if tag=='new_bee':
      fit(ckey+'/bee_excess',x,['bee_excess','climate_res'],t+['bee_pool_turnover'])
     if scope!='conspecific':
      for f in ['db12_floral_symmetry','db12_flower_primary_color','db12_floral_form','db12_tube_depth_class']:
       fit(ckey+'/'+tag+'/'+f,x,[y,'climate_res',f],t)
    x=w[w.old_whole_degree.ge(m)&w.new_whole_degree.ge(m)]
    fit(ckey+'/whole_matched',x,['new_whole_guild','old_whole_guild','climate_res'],['new_fd','new_pool_log_visitors','old_whole_logdegree','new_whole_logdegree','log_distance','log_cells'])
    x=w[w.old_bee_degree.ge(m)&w.new_bee_degree.ge(m)]
    fit(ckey+'/bee_matched',x,['new_bee_identity','old_bee_identity','climate_res'],['new_fd','new_pool_log_visitors','old_bee_logdegree','new_bee_logdegree','log_distance','log_cells'])
 print('coverage m2',json.dumps({k:v for k,v in cov.items() if k.endswith('/m2') and ('strict' in k or 'distinct' in k)}),flush=True)
 out={'coverage':cov,'results':results,'support':support,'moments':mom}
 (O/'results.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':')).encode(),mtime=0));print('fits',len(mom),flush=True)
if __name__=='__main__':main()
