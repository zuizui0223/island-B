"""Expanded direct visitation carrier, exact-overlap conditioned functional TV.
Null selects from independent other-genus observed visitor pools, preserves
each plant's number of identified visitors AND exact shared identity count.
No inferred pollen delivery or species dispersal. No geography/traits
complete-case selection for descriptive analyses.
"""
import pathlib,sys,json,hashlib,functools
import numpy as np,pandas as pd
from scipy.stats import t
from matched218 import G,P,O,measures
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v214'))
from macro214 import fit_multi
def main():
 l=pd.read_csv(P/'v216_owner/named216.csv.gz',keep_default_na=False)
 pro={};pool={};gix={g:i for i,g in enumerate(G)}
 for k,z in l.groupby(['island_id','species']):
  a=z[z.guild.isin(G)].drop_duplicates('visitor_key')
  if len(a) and len(a)/z.visitor_key.nunique()>=.5:pro[k]=dict(zip(a.visitor_key,a.guild))
 ll=l[l.guild.isin(G)].drop_duplicates(['island_id','genus','visitor_key'])
 for i,z in ll.groupby('island_id'):
  whole=dict(zip(z.visitor_key,z.guild));freq=z.groupby('visitor_key').genus.nunique()
  for g,a in z[z.visitor_key.map(freq).eq(1)].groupby('genus'):
   pool[i,g]={v:gix[c] for v,c in whole.items() if v not in set(a.visitor_key)}
  pool[i,None]={v:gix[c] for v,c in whole.items()}
 @functools.lru_cache(None)
 def getpool(i,g):return pool.get((i,g),pool.get((i,None),{}))
 @functools.lru_cache(None)
 def null(i,j,g,n,m,k):
  A=getpool(i,g);B=getpool(j,g)
  C=A.keys()&B.keys()
  if len(A)<n or len(B)<m or len(C)<k or len(A.keys()|B.keys())<n+m-k:return np.nan,0
  rng=np.random.default_rng(int.from_bytes(hashlib.sha256(f'{i}|{j}|{g}|{n}|{m}|{k}'.encode()).digest()[:8],'little'))
  if i==j:
   counts=np.bincount(list(A.values()),minlength=len(G));vals=[]
   for h in rng.multivariate_hypergeometric(counts,k,size=256):
    a=rng.multivariate_hypergeometric(counts-h,n-k);b=rng.multivariate_hypergeometric(counts-h-a,m-k)
    vals.append(1-np.minimum((h+a)/n,(h+b)/m).sum())
   return float(np.mean(vals)),len(vals)
  union=sorted(A.keys()|B.keys());index={v:e for e,v in enumerate(union)}
  av=np.array([index[v] for v in sorted(A)]);bv=np.array([index[v] for v in sorted(B)]);cv=np.array([index[v] for v in sorted(C)],dtype=int);gc=np.array([A[v] if v in A else B[v] for v in union]);vals=[]
  for x in range(1800):
   c=rng.choice(cv,k,replace=False) if k else np.array([],dtype=int)
   a0=av[~np.isin(av,c)] if k else av;b0=bv[~np.isin(bv,c)] if k else bv
   a=rng.choice(a0,n-k,replace=False);b=rng.choice(b0,m-k,replace=False)
   if np.intersect1d(a,b,assume_unique=True).size:continue
   pa=np.bincount(gc[np.concatenate([c,a])],minlength=len(G))/n
   pb=np.bincount(gc[np.concatenate([c,b])],minlength=len(G))/m
   vals.append(1-np.minimum(pa,pb).sum())
   if len(vals)>=128:break
  return (float(np.mean(vals)) if len(vals)>=64 else np.nan),len(vals)
 q=pd.read_csv(P/'v216_owner/direct216_augmented.csv.gz',low_memory=False)
 assert not q.duplicated(['i','sa','j','sb']).any()
 rows=[]
 for r in q.itertuples(index=False):
  a=pro[r.i,r.sa];b=pro[r.j,r.sb];k=len(a.keys()&b.keys());v=measures(a,b)
  exp,n=null(r.i,r.j,r.genus,len(a),len(b),k)
  rows.append({'guild_tv':v['guild'],'taxon_tv':v['taxon'],'replacement_tv':v['replacement'],'expected_tv':exp,'preservation_tv':exp-v['guild'],'accept':n,'shared_ids':k})
 q=pd.concat([q,pd.DataFrame(rows)],axis=1)
 q['oceanic']=q.origin.eq('oceanic').astype(float)
 q.to_csv(O/'conditional_pairs.csv.gz',index=False)
 panels={};fits={};moments={}
 for m in [1,2,3]:
  for ori in ['all','oceanic']:
   for scale in ['within','between']:
    for pair in ['distinct','strict','same']:
     z=q[q.degree.ge(m)&q.between.eq(int(scale=='between'))]
     if ori!='all':z=z[z.origin.eq(ori)]
     if pair=='distinct':z=z[~z.conspecific]
     elif pair=='strict':z=z[z.strict]
     else:z=z[z.conspecific]
     if z.empty:continue
     zz=z.dropna(subset=['expected_tv'])
     cols=['taxon_tv','guild_tv','replacement_tv','expected_tv','preservation_tv']
     u=zz.groupby(['block','island_id','genus'])[cols].mean().reset_index()
     v=u.groupby(['block','island_id'])[cols].mean().reset_index().groupby('block')[cols].mean()
     if v.empty:continue
     tag=f'{m}/{ori}/{scale}/{pair}'
     out={'eligible_pairs':len(z),'conditioned_pairs':len(zz),'units':len(u),'island_pairs':u.island_id.nunique(),'genera':u.genus.nunique(),'blocks':len(v),'block_values':v.to_dict('index'),'mean':{}}
     for k in cols:
      x=v[k].to_numpy();m0=float(x.mean());N=len(x);ci=None if N<2 else [m0-float(t.ppf(.975,N-1)*np.std(x,ddof=1)/np.sqrt(N)),m0+float(t.ppf(.975,N-1)*np.std(x,ddof=1)/np.sqrt(N))]
      out['mean'][k]={'mean':m0,'ci':ci,'positive_blocks':int((x>0).sum()),'leave_block_range':None if N<2 else [float((x.sum()-x.max())/(N-1)),float((x.sum()-x.min())/(N-1))]}
     panels[tag]=out
     if pair!='distinct':continue
     for mode,terms in [('light',['fd','pool_log_visitors','log_degree','log_degree_imbalance']),('full',['fd','pool_log_visitors','log_degree','log_degree_imbalance','area','fragment','climate_heterogeneity','outer_gap','nearest_island'])]:
      if scale=='between':terms=terms+['log_distance','pool_guild_gap']
      if ori=='all':terms=terms+['oceanic']
      key=tag+'/'+mode
      f,mm=fit_multi(zz,['guild_tv','expected_tv','preservation_tv'],terms,['fd','fragment','climate_heterogeneity','log_distance','pool_guild_gap'])
      fits[key]=f
      if mm:moments[key]=mm
 result={'pairs':len(q),'conditioned':int(q.expected_tv.notna().sum()),'panels':panels,'models':fits,'moments':moments}
 (O/'conditional218.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
 print('pairs',len(q),'conditioned',result['conditioned'],'fit',len(moments),flush=True)
 for k,v in panels.items():
  if k.startswith('2/') and k.endswith('/distinct'):
   print(k,v['conditioned_pairs'],v['blocks'],v['mean']['taxon_tv'],v['mean']['guild_tv'],v['mean']['preservation_tv'],flush=True)
if __name__=='__main__':main()
