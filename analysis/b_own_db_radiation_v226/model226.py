"""Functional replacement and observed backup. Exact TV mass decomposition;
degree-preserving, independent nonfocal opportunity nulls. No pollen flow claim."""
from pathlib import Path
import sys,itertools,json,gzip
from functools import lru_cache
import numpy as np,pandas as pd
from scipy.stats import hypergeom
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v226_owner';O.mkdir(exist_ok=True)
for v in ['224','221','220','216']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from model224 import G
from rates221 import geo_data
from model220 import fit,summary
GC={g:i for i,g in enumerate(G)}
def counts(v):return np.bincount([GC[x] for x in v.values()],minlength=len(G))
def backup(c):
 d=sum(c)
 return sum(k/d*(1-.5**(k-1)) for k in c if k>0)
@lru_cache(maxsize=200000)
def null_backup(c,d):
 N=sum(c);ans=0.
 for k in c:
  if k==0:continue
  x=np.arange(min(k-1,d-1)+1)
  ans+=k/N*np.dot(1-.5**x,hypergeom.pmf(x,N-1,k-1,d-1))
 return float(ans)
@lru_cache(maxsize=200000)
def null_min(c,d,e,f):
 N=sum(c);M=sum(e);a=0.
 for k,l in zip(c,e):
  x=np.arange(min(k,d)+1);y=np.arange(min(l,f)+1)
  a+=np.sum(np.minimum(x[:,None]/d,y[None,:]/f)*hypergeom.pmf(x,N,k,d)[:,None]*hypergeom.pmf(y,M,l,f)[None,:])
 return float(a)
def decompose(a,b):
 # dictionaries of visitor: (guild, positive weight), normalized separately
 da=sum(v[1] for v in a.values());db=sum(v[1] for v in b.values())
 p={k:v[1]/da for k,v in a.items()};q={k:v[1]/db for k,v in b.items()}
 n=1-sum(min(p[k],q[k]) for k in p.keys()&q.keys())
 aa=np.zeros(len(G));bb=aa.copy()
 for k,v in p.items():aa[GC[a[k][0]]]+=v
 for k,v in q.items():bb[GC[b[k][0]]]+=v
 f=.5*np.abs(aa-bb).sum();comp=n-f
 assert comp>=-1e-10 and n>=-1e-10 and n<=1+1e-10
 return max(0,n),max(0,f),max(0,comp)
class Pools:
 def __init__(self,l,keys):
  self.keys=keys;self.tables={k if isinstance(k,tuple) else (k,):v for k,v in l.groupby(keys)}
  self.profiles={}
  for k,w in self.tables.items():
   self.profiles[k]={s:dict(zip(v.visitor_key,v.guild)) for s,v in w.groupby('species')}
 @lru_cache(maxsize=50000)
 def pool(self,k,gens):
  if k not in self.tables:return None
  w=self.tables[k];w=w[~w.genus.isin(gens)]
  if w.genus.nunique()<3 or w.species.nunique()<5 or len(w)<10:return None
  u=w[['visitor_key','guild']].drop_duplicates();v=dict(zip(u.visitor_key,u.guild));c=tuple(counts(v));N=len(v)
  if N<8:return None
  profiles=[counts(x) for s,x in self.profiles[k].items() if s.split()[0] not in gens]
  if len(profiles)<5:return None
  dd=np.array([sum(x) for x in profiles])
  b=np.array([backup(x) for x in profiles]);nb=np.array([null_backup(c,int(t)) for t in dd])
  # Only observed named visitor profiles; for one detected visitor backup=0.
  # Conditional loss of one visitor: chance at least one other observed visitor
  # in the same guild survives independent 50% loss. Equal plant weighting.
  return {'vis':v,'counts':c,'fd':1-sum(x*(x-1) for x in c)/(N*(N-1)),'poolrich':np.log1p(N),'backup':float(b.mean()),'backup_null':float(nb.mean()),'backup_excess':float((b-nb).mean()),'pooldegree':float(np.log1p(dd).mean()),'poolplants':np.log1p(len(profiles)),'back2':float(b[dd>=2].mean()) if sum(dd>=2)>=3 else np.nan,'back2ex':float((b-nb)[dd>=2].mean()) if sum(dd>=2)>=3 else np.nan}
 def pair(self,x,keys1,keys2,gens):
  p=self.pool(keys1,gens);q=self.pool(keys2,gens)
  if p is None or q is None:return None
  a=self.profiles[keys1].get(x.sa);b=self.profiles[keys2].get(x.sb)
  if a is None or b is None:return None
  d,e=len(a),len(b)
  if min(d,e)<2 or d>len(p['vis']) or e>len(q['vis']):return None
  idtv,gtv,co=decompose({k:(v,1) for k,v in a.items()},{k:(v,1) for k,v in b.items()})
  id0=1-len(p['vis'].keys()&q['vis'].keys())*(d/len(p['vis']))*(e/len(q['vis']))/max(d,e)
  g0=1-null_min(p['counts'],d,q['counts'],e);co0=id0-g0
  assert co0>=-1e-8
  out={'idtv':idtv,'gtv':gtv,'comp':co,'idnull':id0,'gnull':g0,'compnull':co0,'idex':idtv-id0,'gex':gtv-g0,'compex':co-co0,'plantbackup':(backup(counts(a))+backup(counts(b)))/2}
  for c in ['fd','poolrich','backup','backup_null','backup_excess','pooldegree','poolplants','back2','back2ex']:out[c]=(p[c]+q[c])/2
  out['poolgap']=.5*sum(abs(np.array(p['counts'])/len(p['vis'])-np.array(q['counts'])/len(q['vis'])))
  return out

def getdata():
 l=pd.read_csv(P/'v224_owner/named224.csv.gz');pool=Pools(l,['island_id'])
 d=pd.concat([pd.read_csv(P/'v225_owner/congener225.csv.gz'),pd.read_csv(P/'v224_owner/same_species224.csv.gz')],ignore_index=True)
 rows=[]
 for x in d.itertuples(index=False):
  y=pool.pair(x,(x.i,),(x.j,),(x.genus,))
  if y:rows.append(dict(x._asdict())|y)
 a=pd.DataFrame(rows);a.to_csv(O/'pairs226.csv.gz',index=False)
 z=pd.read_csv(P/'v216_owner/named216.csv.gz')
 z=z.merge(l[['island_id','species','visitor_key','guild']].drop_duplicates(),on=['island_id','species','visitor_key','guild'],how='inner')
 z=z[['island_id','study','species','genus','visitor_key','guild']].drop_duplicates()
 pp=Pools(z,['island_id','study']);c=pd.read_csv(P/'v225_owner/community225.csv.gz',low_memory=False)
 rows=[]
 for x in c.itertuples(index=False):
  gens=tuple(sorted({x.sa.split()[0],x.sb.split()[0]}))
  y=pp.pair(x,(x.i,x.study),(x.j,x.study),gens)
  if y:rows.append(dict(x._asdict())|y)
 c=pd.DataFrame(rows);c.to_csv(O/'community226.csv.gz',index=False)
 # Matched phylogeny-rate panels: exclude full focal genus from local
 # network and average local-island values for the archipelago panel.
 geo,_=geo_data();ge=geo.set_index('island_id')
 r=pd.read_csv(P/'v221_owner/rates221.csv.gz')
 ctx=[];studies={}
 for u,st in pp.tables:studies.setdefault(u,[]).append(st)
 for (scale,i,gen),w in r.groupby(['scale','i','genus']):
  islands=[i] if scale=='island' else geo.loc[geo.reg.eq(i),'island_id'].tolist()
  kk=[(u,pool.pool((u,),(gen,))) for u in islands];kk=[(u,v) for u,v in kk if v is not None]
  if not kk:continue
  vals={x:float(np.mean([v[x] for u,v in kk])) for x in ['fd','poolrich','backup','backup_null','backup_excess','pooldegree','poolplants']}
  vals['consensus']=all(ge.loc[u].origin_gift=='oceanic' and ge.loc[u].origin_manual=='oceanic' for u in islands)
  vals['n_network_islands']=len(kk)
  ctx.append({'scale':scale,'i':i,'genus':gen,'context':'pooled',**vals})
  # Same-study observation portfolios: average eligible studies within each
  # island, then islands. Prevent across-study union of visitors creating backup.
  src=[]
  for u in islands:
   pp0=[pp.pool((u,st),(gen,)) for st in studies.get(u,[])]
   pp0=[v for v in pp0 if v is not None]
   if pp0:src.append({x:float(np.mean([v[x] for v in pp0])) for x in ['fd','poolrich','backup','backup_null','backup_excess','pooldegree','poolplants']})
  if src:
   sv={x:float(np.mean([v[x] for v in src])) for x in src[0]}
   ctx.append({'scale':scale,'i':i,'genus':gen,'context':'source_local','consensus':vals['consensus'],'n_network_islands':len(src),**sv})
 cols=['fd','poolrich'];r=r.drop(columns=cols).merge(pd.DataFrame(ctx),on=['scale','i','genus'],validate='many_to_many')
 r.to_csv(O/'rates226.csv.gz',index=False)
 return a,c,r

def run():
 a,c,r=getdata();mods={};mom={};des={};dm={}
 def desc(k,w,ys,source=False):
  w=w.dropna(subset=ys)
  if w.empty:return
  keys=['block','pair','i','j','genus'];q=w.groupby(keys+(['study'] if source else []),as_index=False)[ys].mean()
  if source:q=q.groupby(keys,as_index=False)[ys].mean()
  an=summary(q,ys);an['rows']=len(w);an['studies']=int(w.study.nunique()) if 'study' in w else None;des[k]=an
  ar=q.groupby(['block','pair'])[ys].mean().groupby('block').mean()
  dm[k]={y:{'n':len(ar),'sum':float(ar[y].sum()),'sum2':float(np.dot(ar[y],ar[y])),'positive':int((ar[y]>0).sum()),'target':an['values'][y]} for y in ys}
 def add(k,w,ys,xs,inter=[],within=False):
  q=w.dropna(subset=ys+xs).groupby(['block','origin','pair','i','j','genus'],as_index=False)[ys+xs].mean()
  z,m=fit(q,ys,xs,inter,'pair',within=within);mods[k]=z
  if m:mom[k]=m
 ys=['idtv','gtv','comp','idnull','gnull','compnull','idex','gex','compex','backup','backup_null','backup_excess','plantbackup']
 for scope,w in [('congener',a[~a.conspecific]),('same_species',a[a.conspecific]),('community',c)]:
  for ori,z in [('all',w),('consensus',w[w.consensus])]:
   for scale,q in [('within',z[~z.between]),('between',z[z.between])]:
    if q.empty:continue
    tag=f'{scope}/{ori}/{scale}';desc(tag,q,ys,scope=='community')
    if scope=='community':continue
    if scope=='same_species':continue
    desc(tag+'/positive_turnover',q[q.idtv.gt(1e-9)],ys)
    if scale=='between':desc(tag+'/disjoint',q[q.disjoint.eq(1)&q.strict.eq(1)],ys)
    x=['backup_excess','fd','poolrich','pooldegree','logage','degree','imbalance','area','outer','frag250','het']+(['dist','poolgap'] if scale=='between' else [])
    for lbl,xx in [('full',x),('reduced',['backup_excess','fd','logage','degree']+(['dist'] if scale=='between' else []))]:
     add(tag+'/'+lbl,q,['idex','gex','compex'],xx)
     q=q.copy()
     add(tag+'/flower/'+lbl,q,['idex','gex','flower'],xx)
    add(tag+'/interaction',q,['idex','gex','compex'],['backup_excess','fd','logage','degree']+(['dist'] if scale=='between' else []),[('backup_excess','fd')])
 # Same island-pair genus species vs conspecific matched control.
 keys=['block','origin','pair','i','j','genus'];s=a[a.conspecific];d=a[~a.conspecific&a.between];mm=[]
 for k,w in s.groupby(keys):
  q=d[(d.pair==k[2])&(d.genus==k[5])&(d.sa.isin(w.sa)|d.sb.isin(w.sa))]
  if q.empty:continue
  y={};y.update(dict(zip(keys,k)));y['sa']='same';y['sb']='different'
  for x in ['idtv','gtv','comp','idex','gex','compex']:y['delta_'+x]=q[x].mean()-w[x].mean()
  mm.append(y)
 if mm:desc('matched/conspecific_vs_congener',pd.DataFrame(mm),['delta_'+x for x in ['idtv','gtv','comp','idex','gex','compex']])
 # Macro linkage: same sampled lineage/traits; branch density is not true diversification.
 for (context,tree,gate),rr in r.groupby(['context','tree','gate']):
  for scale in ['island','arch']:
   for ori,z in [('all',rr),('consensus',rr[rr.consensus])]:
    for panel,ss in z[z.scale.eq(scale)].groupby('panel'):
     if panel not in ['climate','joint2','flower']:continue
     q=ss.copy();q['strict_density']=np.log1p(q.strict_branch);q['climate_rate_BM']=np.log1p(q.clim_BM);q['climate_rate_OU10']=np.log1p(q.clim_OU10)
     q['logn']=np.log1p(q.n);q['logage']=np.log(q.age)
     q['guild_rate_BM']=np.log1p(q.guild_BM);q['guild_rate_OU10']=np.log1p(q.guild_OU10)
     q['flower_rate']=np.log1p(q.flower_change_per_time)
     x=['backup_excess','fd','poolrich','pooldegree','area','outer','frag250','het','nearest','logn','logage','coverage']
     for typ in ['BM','OU10']:
      yy=['strict_density','climate_rate_'+typ]+(['guild_rate_'+typ] if panel=='joint2' else ['flower_rate'] if panel=='flower' else [])
      tag=f'rates/{context}/{tree}/{gate}/{ori}/{scale}/{panel}/{typ}'
      add(tag+'/full',q,yy,x)
      add(tag+'/reduced',q,yy,['backup_excess','fd','pooldegree','area','frag250','het','logn'])
      if scale=='island':add(tag+'/within_arch',q,yy,x,within=True)
      if typ=='BM':desc(tag,q,yy+['backup','backup_null','backup_excess'])
 receipt={'direct_rows':len(a),'congeners':int((~a.conspecific).sum()),'same_species':int(a.conspecific.sum()),'community_rows':len(c),'community_studies':int(c.study.nunique()),'community_islands':len(set(c.i)|set(c.j)),'community_archipelagos':int(c.block.nunique()),'rate_rows':len(r),'rate_contexts':r[['scale','i','genus']].drop_duplicates().shape[0]}
 out={'receipt':receipt,'models':mods,'moments':mom,'summaries':des,'descriptive_moments':dm}
 (O/'result226.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':')).encode(),mtime=0));print(receipt,'models',len(mom),'desc',len(des),flush=True)
if __name__=='__main__':run()
