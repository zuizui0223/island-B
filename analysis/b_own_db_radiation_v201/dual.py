"""Exact taxonomic replacement decomposed into within- and between-function
turnover at equal cross-draw probability scale, rather than comparing Jaccard
with a different guild distance. All visitor identities equally weighted."""
import sys,pathlib,gzip,json,functools,itertools
import numpy as np,pandas as pd
from collections import Counter
from integrate import O,P,R,load,v
from paired_excess import model
from endemic_pairs import hav
KEY=['island_id','genus','block'];PAIR=['island_id','genus','sa','sb'];FOCUS=['mean','fd','local_backup','fd_backup','autofertility','fd_assurance']
def keep(l,reg):
 l=l.assign(guild=l.visitor_key.map(reg).fillna('unresolved'))
 d={};pool={}
 for k,w in l.groupby(['island_id','species']):
  a=w[['visitor_key','guild']].drop_duplicates();z=a[a.guild.ne('unresolved')]
  if len(z) and len(z)/len(a)>=.5:d[k]=dict(zip(z.visitor_key,z.guild))
 p={i:w[['genus','visitor_key','guild']].drop_duplicates() for i,w in l[l.guild.ne('unresolved')].groupby('island_id')}
 @functools.lru_cache(None)
 def pool(i,g):
  if i not in p:return {}
  a=p[i];a=a[a.genus.ne(g)][['visitor_key','guild']].drop_duplicates();return dict(zip(a.visitor_key,a.guild))
 return d,pool
def breakdown(a,b):
 n=len(a)*len(b)
 if not n:return (np.nan,np.nan,np.nan)
 x,y=Counter(a.values()),Counter(b.values())
 same=sum(x[k]*y[k] for k in x)/n
 exact=len(set(a)&set(b))/n
 # Different identities with same functional guild; across-guild replacement.
 return 1-same,same-exact,exact
def support(q):return dict(pairs=len(q),units=len(q[KEY].drop_duplicates()),geographic_pairs=q.island_id.nunique(),genera=q.genus.nunique(),blocks=q.block.nunique())
def main():
 n,l,reg=load();d,pool=keep(l,reg)
 p=pd.read_csv(O/'pairs.csv.gz',low_memory=False);old=pd.read_csv(P/'v199_owner/pairs.csv.gz',low_memory=False)
 p=p.merge(old[PAIR].assign(frozen=True),on=PAIR,how='left',validate='one_to_one');p['frozen']=p.frozen.eq(True)
 rec={'strict_v199':int(old.strict.sum()),'strict_v201':int(p.strict.sum()),'strict_retained':int((p.strict&p.frozen).sum())}
 # Expand strict descriptive support even if nonfocal context is too sparse.
 status=pd.read_csv(P/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
 status=status[status.origin_status.eq('native')&status.endemic_status.eq('endemic')][['island_id','species']].drop_duplicates();ranges=n.groupby('species').island_id.nunique()
 status=status[status.species.map(ranges).eq(1)&status.apply(lambda r:(r.island_id,r.species) in d,axis=1)]
 status['genus']=status.species.str.split().str[0]
 geo=pd.read_csv(P/'corrected_geo.csv',dtype={'island_id':str}).drop_duplicates('island_id').set_index('island_id')
 raw=[]
 for g,w in status.groupby('genus'):
  for (i,sa),(h,sb) in itertools.combinations(w[['island_id','species']].itertuples(index=False,name=None),2):
   if i==h or sa==sb or i not in geo.index or h not in geo.index:continue
   if hav(geo.loc[i,['island_latitude','island_longitude']].to_numpy(float),geo.loc[h,['island_latitude','island_longitude']].to_numpy(float))>1000:continue
   a,b=d[i,sa],d[h,sb];x,y,z=breakdown(a,b);raw.append((i,h,g,sa,sb,min(len(a),len(b)),x,y,z))
 q=pd.DataFrame(raw,columns=['island_a','island_b','genus','sa','sb','degree','different_guild','replacement','same_identity'])
 q.to_csv(O/'strict_observed_descriptive.csv.gz',index=False)
 rec['strict_no_pool']={str(m):dict(pairs=len(q[q.degree.ge(m)]),genera=q[q.degree.ge(m)].genus.nunique(),islands=len(set(q.loc[q.degree.ge(m),'island_a'])|set(q.loc[q.degree.ge(m),'island_b']))) for m in [1,2,3]}
 rows=[]
 for r in p.itertuples(index=False):
  i,h=r.island_id.split('|');a=d.get((i,r.sa));b=d.get((h,r.sb));u=pool(i,r.genus);w=pool(h,r.genus)
  if a is None or b is None or min(len(u),len(w))<8:continue
  x=breakdown(a,b);y=breakdown(u,w);assert abs(sum(x)-1)<1e-9 and abs(sum(y)-1)<1e-9
  rows.append(dict(island_id=r.island_id,genus=r.genus,sa=r.sa,sb=r.sb,degree=min(len(a),len(b)),guild_change=x[0],within_replacement=x[1],identity_equal=x[2],guild_excess=x[0]-y[0],replacement_excess=x[1]-y[1],identity_excess=x[2]-y[2]))
 q=pd.DataFrame(rows).merge(p,on=PAIR,validate='one_to_one')
 q['identity_change']=1-q.identity_equal;q['within_fraction']=q.within_replacement/q.identity_change.where(q.identity_change.gt(1e-10))
 q.to_csv(O/'dual_pairs.csv.gz',index=False)
 # Pair-level identity and guild decomposition use identical set for both axes.
 results={};mom={};sup={}
 for m in [2,3]:
  z=q[q.degree.ge(m)].copy();co=z[z.conspecific];diff=z[~z.conspecific].copy()
  for y in ['guild_change','within_replacement','identity_equal']:
   lu={(r.island_id,r.genus,r.sa):getattr(r,y) for r in co.itertuples()}
   def anchor(r):
    a=[lu[k] for k in [(r.island_id,r.genus,r.sa),(r.island_id,r.genus,r.sb)] if k in lu];return np.mean(a) if a else np.nan
   diff[y+'_anchor']=diff[y]-diff.apply(anchor,axis=1)
  for name,w in [('expanded',diff),('frozen',diff[diff.frozen]),('strict',diff[diff.strict]),('disjoint',diff[diff.disjoint]),('anchor',diff[diff.guild_change_anchor.notna()])]:
   tag=f'{m}/{name}';sup[tag]=support(w)
   if not len(w):continue
   w=w.copy();u=w.groupby(KEY)[['fd','local_backup','autofertility']].mean().reset_index()
   for a,b,c in [('fd','local_backup','fd_backup'),('fd','autofertility','fd_assurance')]:
    t=u.dropna(subset=[a,b]);wt=1/t.groupby('island_id').island_id.transform('size')
    def norm(k):
     if not len(t):return np.nan
     mu=np.average(t[k],weights=wt);sd=np.sqrt(np.average((t[k]-mu)**2,weights=wt));return (w[k]-mu)/sd if sd>1e-9 else np.nan
    w[c]=norm(a)*norm(b)
   ys=['guild_change_anchor','within_replacement_anchor','identity_equal_anchor'] if name=='anchor' else ['guild_excess','replacement_excess','identity_excess']
   covars=['log_distance','pool_log_visitors','log_degree'];terms={'mean':[],'dual':['fd','local_backup','fd_backup'],'adjusted':['fd','local_backup','fd_backup']+covars,'terrain':['fd','local_backup','fd_backup']+covars+['fragment','climate_heterogeneity'],'assurance':['fd','autofertility','fd_assurance']+covars}
   for spec,tt in terms.items():
    # Use identical complete-case units for all three response dimensions.
    zz=w.dropna(subset=ys+tt).groupby(KEY)[ys+tt].mean().reset_index()
    for y in ys:
     if not len(zz):continue
     k=f'{tag}/{spec}/{y}';r,a=model(zz,y,tt,FOCUS);results[k]=r
     if a is not None:mom[k]=a
    # Check algebraic coefficient closure, exact up to numeric precision.
    ks=[f'{tag}/{spec}/{y}' for y in ys]
    if all(results.get(k,{}).get('status')=='fit' for k in ks):
     for t in results[ks[0]]['coefficients']:
      assert abs(sum(results[k]['coefficients'][t]['beta'] for k in ks))<1e-8
 # Externally source-verified island-endemic host cases, not changed owner ledger.
 b=pd.read_csv(O/'brood_source.csv.gz')
 official={'huahineense':('Huahine','Phyllanthus huahineensis'),'nadeaudii':('Moorea','Phyllanthus nadeaudii'),'grayanus':('Tahiti','Phyllanthus grayanus'),'orohenense':('Tahiti','Phyllanthus orohenensis'),'papenooense':('Tahiti','Phyllanthus papenooensis')}
 b=b[b.clade_only&b.source_epithet.isin(official)].copy();assert all(b.apply(lambda r:official[r.source_epithet][0]==r.island,axis=1))
 cases=[]
 for (sa,a),(sb,c) in itertools.combinations(b.groupby('source_epithet'),2):
  if a.island.iloc[0]==c.island.iloc[0]:continue
  x=a.groupby('visitor').n.sum();y=c.groupby('visitor').n.sum();common=x.index.intersection(y.index)
  cases.append(dict(plant_a=official[sa][1],plant_b=official[sb][1],same_clade_probability=float((x.loc[common]*y.loc[common]).sum()/x.sum()/y.sum()),shared_clade=bool(len(common)),moth_a=int(x.sum()),moth_b=int(y.sum())))
 rec['brood_external']={'single_island_endemic_hosts':len(official),'cross_island_pairs':len(cases),'pairs_no_shared_clade':sum(not c['shared_clade'] for c in cases),'pairs_shared_clade':sum(c['shared_clade'] for c in cases),'cases':cases}
 data=dict(receipt=rec,support=sup,results=results,moments=mom)
 (O/'dual_results.json.gz').write_bytes(gzip.compress(json.dumps(data,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0));print(rec,sup,'fit',len(mom),flush=True)
if __name__=='__main__':main()
