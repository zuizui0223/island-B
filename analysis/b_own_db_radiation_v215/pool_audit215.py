"""Contrast realized divergence with degree-matched independent community expectation.
Archipelago-level descriptive support and leave-archipelago mean range; no
pseudoreplication via pair-level t tests."""
import pathlib,sys,json,gzip
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v214'))
from macro214 import P,fit_multi,support
O=P/'v215_owner'
def main():
 q=pd.read_csv(O/'direct215.csv.gz',low_memory=False);v=json.load(gzip.open(O/'conservation215.json.gz','rt'))
 desc={}
 for m in [1,2,3]:
  for ori,u in [('all',q),('oceanic',q[q.origin.eq('oceanic')]),('continental',q[q.origin.eq('continental')])]:
   u=u[u.degree.ge(m)&u.null_guild.notna()].copy()
   for scale,w in [('within',u[u.between.eq(0)]),('between',u[u.between.eq(1)])]:
    for scope,z in [('congener',w[~w.conspecific]),('strict',w[w.strict]),('disjoint',w[w.disjoint]),('conspecific',w[w.conspecific])]:
     if not len(z):continue
     # Three nested balanced summary schemes: raw pairs, equal genus-site,
     # equal island-pair then equal archipelago; no bootstrap over dependent pairs.
     cols=['guild','identity','null_guild','preservation','fd']
     a=z.groupby(['block','island_id','genus'])[cols].mean().reset_index();b=a.groupby(['block','island_id'])[cols].mean().reset_index();c=b.groupby('block')[cols].mean()
     k=f'm{m}/{ori}/{scale}/{scope}'
     desc[k]={'support':support(z),'island_pair_balanced':b[cols].mean().to_dict(),'archipelago_balanced':c.mean().to_dict(),'archipelago_means':{k:r.to_dict() for k,r in c.iterrows()},'positive_archipelagos':int(c.preservation.gt(0).sum()),'archipelagos':len(c),'loo_range':[float(x) for x in [min(c.drop(index=k).preservation.mean() for k in c.index),max(c.drop(index=k).preservation.mean() for k in c.index)]] if len(c)>1 else None}
     terms=['fd','pool_log_visitors','log_degree','log_degree_imbalance','fragment','climate_heterogeneity']+(['log_distance','pool_guild_gap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else [])
     for label,tt in [('geom',terms),('reduced',['fd','pool_log_visitors','log_degree']+(['log_distance','pool_guild_gap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else []))]:
      for ys,tag in [(['guild','null_guild','preservation'],'opportunity'),(['preservation','identity'],'preservation_identity')]:
       key='audit/'+k+'/'+tag+'/'+label;v['coverage'][key]=support(z.dropna(subset=ys+tt));r,mom=fit_multi(z,ys,tt,['fd','fragment','climate_heterogeneity','pool_guild_gap']);v['results'][key]=r
       if mom:v['moments'][key]=mom
 # Same carrier conditional preservation controlling exact partner overlap.
 conditional={}
 for m in [1,2,3]:
  for ori,u in [('all',q),('oceanic',q[q.origin.eq('oceanic')]),('continental',q[q.origin.eq('continental')])]:
   u=u[u.degree.ge(m)&u.conditional_null.notna()]
   for scale,w in [('within',u[u.between.eq(0)]),('between',u[u.between.eq(1)])]:
    for scope,z in [('congener',w[~w.conspecific]),('strict',w[w.strict]),('disjoint',w[w.disjoint]),('conspecific',w[w.conspecific])]:
     if not len(z):continue
     cols=['guild','identity','null_guild','preservation','conditional_null','conditional_preservation','fd']
     a=z.groupby(['block','island_id','genus'])[cols].mean().reset_index();b=a.groupby(['block','island_id'])[cols].mean().reset_index();c=b.groupby('block')[cols].mean()
     k=f'm{m}/{ori}/{scale}/{scope}';conditional[k]={'support':support(z),'archipelago_balanced':c.mean().to_dict(),'archipelago_means':{k:r.to_dict() for k,r in c.iterrows()},'positive_archipelagos':int(c.conditional_preservation.gt(0).sum()),'archipelagos':len(c),'loo_range':[float(x) for x in [min(c.drop(index=k).conditional_preservation.mean() for k in c.index),max(c.drop(index=k).conditional_preservation.mean() for k in c.index)]] if len(c)>1 else None}
     tt=['fd','pool_log_visitors','log_degree','log_degree_imbalance','fragment','climate_heterogeneity']+(['log_distance','pool_guild_gap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else [])
     for label,terms in [('geom',tt),('reduced',['fd','log_degree','pool_log_visitors']+(['log_distance','pool_guild_gap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else []))]:
      ys=['guild','conditional_null','conditional_preservation'];tag='conditional/'+k+'/'+label;v['coverage'][tag]=support(z.dropna(subset=ys+terms));r,mom=fit_multi(z,ys,terms,['fd','fragment','climate_heterogeneity','pool_guild_gap']);v['results'][tag]=r
      if mom:v['moments'][tag]=mom
 v['conditional_audit']=conditional
 v['opportunity_audit']=desc;v['receipt']['fits']=len(v['moments']);v['receipt']['attempts']=len(v['results'])
 v['integration']=json.loads((O/'integration215.json').read_text());v['dopi_source']=json.loads((P/'v215_dopi/receipt.json').read_text());v['dopi_join']=json.loads((O/'dopi215_receipt.json').read_text())
 (O/'conservation215_final.json.gz').write_bytes(gzip.compress(json.dumps(v,separators=(',',':'),allow_nan=False).encode(),mtime=0));print(v['receipt'])
 for k in ['m2/oceanic/between/congener','m2/oceanic/between/strict','m2/oceanic/within/congener','m2/all/within/congener','m2/oceanic/between/conspecific']:
  print('conditional',k,conditional.get(k,{}),flush=True)
  r=desc[k];print(k,r['archipelago_balanced'],r['positive_archipelagos'],r['archipelagos'],r['loo_range'],flush=True)
 for k in ['audit/m2/all/within/congener/opportunity/reduced','audit/m2/all/within/congener/opportunity/geom','audit/m2/all/between/congener/opportunity/reduced']:
  a=v['results'][k];print(k,a['status'],a.get('coefficients',{}).get('fd',{}),flush=True)
if __name__=='__main__':main()
