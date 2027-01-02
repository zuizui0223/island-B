"""Matched three-profile and reciprocal four-profile comparison.
Positive visitation identities only. Functional turnover is total variation of
empirical guild composition, not effective pollen transport. Equal-degree
rarefaction is exact expectation, not simulated visitation frequency.
"""
import pathlib,json,math,itertools,collections,functools,hashlib
import pandas as pd,numpy as np
from scipy.stats import hypergeom,t,spearmanr
import sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v214'))
from macro214 import fit_multi
P=pathlib.Path('private_inputs')
O=P/'v218_owner';O.mkdir(exist_ok=True)
G=['bombus','non_bombus_bees','diptera','lepidoptera','beetle','nonbee_hymenoptera','flower_visiting_birds','flower_visiting_bats','mammal']
@functools.lru_cache(None)
def surv(n,k,m):
 return hypergeom.sf(np.arange(m),n,k,m)
def measures(a,b,rarefy=0):
 # Probability mass evenly distributed among distinct identified visitor taxa.
 n,h=len(a),len(b);c=len(a.keys()&b.keys())
 aa=np.array([sum(v==g for v in a.values()) for g in G]);bb=np.array([sum(v==g for v in b.values()) for g in G])
 if rarefy:
  m=rarefy
  if min(n,h)<m:return None
  T=1-c*m/(n*h)
  F=1-sum(float(surv(n,int(x),m)@surv(h,int(y),m)) for x,y in zip(aa,bb))/m
 else:
  T=1-c/max(n,h)
  F=1-np.minimum(aa/n,bb/h).sum()
 assert -1e-8<=F<=T+1e-8<=1+1e-7
 return dict(taxon=float(T),guild=float(F),replacement=float(T-F),same_taxon=float(1-T),same_guild=float(1-F))
def pairkey(a,b):return tuple(sorted((a,b)))
def main():
 l=pd.read_csv(P/'v216_owner/named216.csv.gz',keep_default_na=False)
 # Only unambiguous, named positive visitors; >50% classification gate as v216.
 pro={}
 for k,z in l.groupby(['island_id','species']):
  a=z[z.guild.isin(G)].drop_duplicates('visitor_key')
  if len(a) and len(a)/z.visitor_key.nunique()>=.5:pro[k]=dict(zip(a.visitor_key,a.guild))
 q=pd.read_csv(P/'v216_owner/direct216_augmented.csv.gz',low_memory=False)
 lookup={pairkey((r.i,r.sa),(r.j,r.sb)):r for r in q.itertuples(index=False)}
 # Audit exact original distance reconstruction before new metrics.
 errs=[]
 for k,r in lookup.items():
  a,b=map(pro.get,k)
  if a is None or b is None:continue
  aa=np.array([sum(v==g for v in a.values())/len(a) for g in G])
  bb=np.array([sum(v==g for v in b.values())/len(b) for g in G])
  errs.append(abs(.5*np.sum((np.sqrt(aa)-np.sqrt(bb))**2)-r.guild))
 assert len(errs)==len(lookup) and max(errs)<1e-9, (len(errs),len(lookup),max(errs))
 @functools.lru_cache(None)
 def d(k,m):return measures(pro[k[0]],pro[k[1]],max(m,0))
 # For same species A on i and j, B on j: compare cross-island conspecific
 # A_i-A_j, cross-island congener A_i-B_j, within-island congener A_j-B_j.
 # B may be present on i; a separate fully crossed quartet tests that case.
 trip=[];quart=[]
 for (pair,genus,block),z in q[q.between.eq(1)].groupby(['island_id','genus','block']):
  i,j=z.i.iloc[0],z.j.iloc[0]
  aa=set(z.sa);bb=set(z.sb);common=aa&bb
  # Exact original pair availability, not inferred by co-occurrence.
  for m in [0,-2,-3,2,3]:
   for A in sorted(common):
    for x,y,alts in [(i,j,bb),(j,i,aa)]:
     a=(x,A);b=(y,A)
     if pairkey(a,b) not in lookup:continue
     for B in sorted(alts-{A}):
      c=(y,B);keys=[pairkey(a,b),pairkey(a,c),pairkey(b,c)]
      if not all(k in lookup for k in keys):continue
      if min(map(lambda k:len(pro[k]),(a,b,c)))<max(1,abs(m)):continue
      rr=lookup[keys[0]]
      record=dict(island_id=pair,genus=genus,block=block,origin=rr.origin,threshold=max(1,abs(m)),rarefied=m,anchor=A,alt=B,direction=y,strict_alt=bool(lookup[keys[1]].strict),fd=rr.fd,area=rr.area,fragment=rr.fragment,climate_heterogeneity=rr.climate_heterogeneity,outer_gap=rr.outer_gap,nearest_island=rr.nearest_island,log_distance=rr.log_distance,pool_gap=rr.pool_guild_gap,pool_log_visitors=rr.pool_log_visitors,degree_imbalance=abs(math.log(len(pro[c]))-math.log(len(pro[b]))))
      vals=[d(k,m) for k in keys]
      for v,lab in zip(vals,['same_between','different_between','different_within']):
       for name,value in v.items():record[lab+'_'+name]=value
      for name in vals[0]:
       record['species_excess_'+name]=vals[1][name]-vals[0][name]
       record['geography_excess_'+name]=vals[0][name]-vals[2][name]
      trip.append(record)
   for A,B in itertools.combinations(sorted(common),2):
    a,b,c,e=(i,A),(j,A),(i,B),(j,B)
    keys=[pairkey(a,b),pairkey(c,e),pairkey(a,e),pairkey(c,b),pairkey(a,c),pairkey(b,e)]
    if not all(k in lookup for k in keys) or min(len(pro[k]) for k in [a,b,c,e])<max(abs(m),1):continue
    rr=lookup[keys[0]];record=dict(island_id=pair,genus=genus,block=block,origin=rr.origin,rarefied=m,fd=rr.fd,A=A,B=B)
    vals=[d(k,m) for k in keys]
    for name in vals[0]:
     ss=np.mean([v[name] for v in vals[:2]]);ds=np.mean([v[name] for v in vals[2:4]]);dw=np.mean([v[name] for v in vals[4:]])
     record.update({f'same_between_{name}':ss,f'different_between_{name}':ds,f'different_within_{name}':dw,f'species_excess_{name}':ds-ss,f'geography_excess_{name}':ss-dw})
    quart.append(record)
 trip=pd.DataFrame(trip);quart=pd.DataFrame(quart)
 trip.to_csv(O/'triplets.csv.gz',index=False);quart.to_csv(O/'quartets.csv.gz',index=False)
 result={'source':{'named_links':len(l),'profiles':len(pro),'exact_carrier_pairs':len(lookup),'hellinger_reconstruction_max_error':max(errs)},'panels':{}}
 # For both contrasts average within genus/island pair, within island pair,
 # then within archipelago. Cluster intervals over archipelago means; exact
 # sign-flip p only descriptive, because blocks are observational.
 cols=[f'{x}_{a}' for x in ['same_between','different_between','different_within','species_excess','geography_excess'] for a in ['taxon','guild','replacement']]
 for name,source in [('triplets',trip),('quartets',quart)]:
  for m in [0,-2,-3,2,3]:
   for origin in ['all','oceanic']:
    w=source[source.rarefied.eq(m)]
    if origin!='all':w=w[w.origin.eq(origin)]
    if w.empty:continue
    v=w.groupby(['block','island_id','genus'])[cols+['fd']].mean().reset_index()
    b=v.groupby(['block','island_id'])[cols].mean().reset_index().groupby('block')[cols].mean()
    B=len(b);out={'rows':len(w),'units':len(v),'island_pairs':v.island_id.nunique(),'genera':v.genus.nunique(),'blocks':B,'block_values':b.to_dict(orient='index'),'mean':{},'loo':{}}
    for k in cols:
     x=b[k].to_numpy();mean=float(x.mean())
     ci=None if B<2 else [mean-float(t.ppf(.975,B-1)*np.std(x,ddof=1)/np.sqrt(B)),mean+float(t.ppf(.975,B-1)*np.std(x,ddof=1)/np.sqrt(B))]
     out['mean'][k]={'mean':mean,'ci':ci,'positive_blocks':int((x>0).sum())}
     if B>1:out['loo'][k]=[float((x.sum()-x.max())/(B-1)),float((x.sum()-x.min())/(B-1))]
    result['panels'][f'{name}/{m}/{origin}']=out
 # FD adjusted same-pair/genus contrast regressions. Replayable cluster score
 # moments retain only aggregate sufficient statistics, never species identities.
 models={};moments={}
 for m in [0,-2,-3,2,3]:
  for origin in ['all','oceanic']:
   a=trip[trip.rarefied.eq(m)].copy()
   if origin!='all':a=a[a.origin.eq(origin)]
   a['oceanic']=a.origin.eq('oceanic').astype(float)
   for mode,controls in [('light',['fd','pool_log_visitors','log_distance','pool_gap','degree_imbalance']),('full',['fd','pool_log_visitors','log_distance','pool_gap','degree_imbalance','area','fragment','climate_heterogeneity','outer_gap','nearest_island'])]:
    if origin=='all':controls=controls+['oceanic']
    for contrast in ['species_excess','geography_excess']:
     ys=[contrast+'_taxon',contrast+'_guild']
     tag=f'{m}/{origin}/{mode}/{contrast}'
     models[tag],mom=fit_multi(a,ys,controls,['fd','pool_gap','fragment','log_distance','climate_heterogeneity'])
     if mom:moments[tag]=mom
 result['models']=models;result['moments']=moments
 # Separate core all-island and oceanic pair descriptive results via same profiles.
 for m in [0,-2,-3,2,3]:
  for ori in ['all','oceanic']:
   for scale in ['within','between']:
    w=[]
    for k,r in lookup.items():
     if ori!='all' and r.origin!=ori:continue
     if r.conspecific or bool(r.between)!=(scale=='between'):continue
     if min(len(pro[k[0]]),len(pro[k[1]]))<max(abs(m),1):continue
     w.append(dict(block=r.block,island_id=r.island_id,genus=r.genus,strict=r.strict,**d(k,m)))
    w=pd.DataFrame(w)
    if w.empty:continue
    for gate in ['all','strict']:
     z=w if gate=='all' else w[w.strict]
     if z.empty:continue
     c=['taxon','guild','replacement'];g=z.groupby(['block','island_id','genus'])[c].mean().reset_index();h=g.groupby(['block','island_id'])[c].mean().reset_index().groupby('block')[c].mean()
     result['panels'][f'pairs/{m}/{ori}/{scale}/{gate}']={'rows':len(z),'units':len(g),'island_pairs':g.island_id.nunique(),'genera':g.genus.nunique(),'blocks':len(h),'block_values':h.to_dict(orient='index'),'mean':h.mean().to_dict()}
 (O/'matched218.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
 for k,v in result['panels'].items():
  if k.startswith('triplets') or k.startswith('quartets'):
   print(k,v['rows'],v['units'],v['blocks'],{c:round(v['mean'][c]['mean'],4) for c in ['species_excess_taxon','species_excess_guild','species_excess_replacement','geography_excess_taxon','geography_excess_guild']})
if __name__=='__main__':main()
