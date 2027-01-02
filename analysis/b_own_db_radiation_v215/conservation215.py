"""Direct positive visitation without requiring climate or floral completeness.
Same-island-pair conspecific baseline and nonfocal, degree-matched guild null.
Neither proxy implies gene flow/causal speciation or effective pollination."""
import pathlib,sys,json,gzip,collections,itertools,hashlib,functools
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v214'))
from macro214 import P,O as OLD,native,fit_multi,source_context,AX,support
O=P/'v215_owner';O.mkdir(exist_ok=True)
GUILDS=['bombus','non_bombus_bees','diptera','lepidoptera','beetle','nonbee_hymenoptera','flower_visiting_birds','flower_visiting_bats','mammal']
def distance(x,y):
 return float(.5*np.sum((np.sqrt(x)-np.sqrt(y))**2))
def hav(a,b):
 a,b=np.radians(a),np.radians(b);dd=b-a;return float(6371*2*np.arcsin(np.sqrt(np.clip(np.sin(dd[0]/2)**2+np.cos(a[0])*np.cos(b[0])*np.sin(dd[1]/2)**2,0,1))))
def main():
 n=native(P);l=pd.read_csv(OLD/'named214.csv.gz',keep_default_na=False)
 reg=json.loads((OLD/'registry214.json').read_text())
 new=O/'new_named215.csv.gz'
 if new.exists():
  x=pd.read_csv(new,keep_default_na=False);l=pd.concat([l,x[l.columns]],ignore_index=True).drop_duplicates(['island_id','plant_key','visitor_key'])
  r=pd.concat([pd.DataFrame(reg.items(),columns=['visitor_key','guild']),l[['visitor_key','guild']]]).drop_duplicates();r=r[r.guild.ne('unresolved')];reg=r[~r.visitor_key.duplicated(False)].set_index('visitor_key').guild.to_dict()
 l['guild']=l.visitor_key.map(reg).fillna('unresolved')
 cx=source_context(n,l,reg)
 geo=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').dropna(subset=['archipelago','origin_manual']).set_index('island_id')
 geo=geo[geo.archipelago.str.strip().ne('')]
 loc=pd.read_csv(P/'corrected_geo.csv').drop_duplicates('island_id').set_index('island_id')
 gdf=pd.read_csv(P/'restore_v190/v190_macro.csv.gz',low_memory=False);gdf=gdf[gdf.panel.eq('full')].drop_duplicates(['island_id','genus']).set_index(['island_id','genus'])
 gco=['area','fragment','climate_heterogeneity','outer_gap','nearest_island']
 st=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
 r=st[st.origin_status.eq('native')].groupby('species').island_id.agg(set).to_dict()
 st=st[st.origin_status.eq('native')&st.endemic_status.isin(['endemic','nonendemic'])].drop_duplicates(['island_id','species'])
 st['strict']=st.endemic_status.eq('endemic')&st.species.map(lambda s:len(r[s])==1);status=st.set_index(['island_id','species']).strict.to_dict()
 full=l[l.guild.isin(GUILDS)].drop_duplicates(['island_id','genus','visitor_key'])
 p={}; pools={};gix={g:i for i,g in enumerate(GUILDS)}
 for i,x in full.groupby('island_id'):
  whole=set(x.visitor_key)
  freq=x.groupby('visitor_key').genus.nunique()
  exc=x[x.visitor_key.map(freq).eq(1)]
  ex={g:set(z.visitor_key) for g,z in exc.groupby('genus')}
  for key in [k for k in cx if k[0]==i]:
   ids=whole-ex.get(key[1],set());a=np.bincount([gix[reg[z]] for z in ids],minlength=len(GUILDS));pools[key]=(ids,a)
 for key,x in l.groupby(['island_id','species']):
  z=x[x.guild.isin(GUILDS)].drop_duplicates('visitor_key')
  if len(z)<1 or len(z)/x.visitor_key.nunique()<.5:continue
  if key not in status or key[0] not in geo.index or key[0] not in loc.index:continue
  ge=x.genus.iloc[0]
  if (key[0],ge) not in cx or (key[0],ge) not in gdf.index or (key[0],ge) not in pools:continue
  ids=set(z.visitor_key);a=np.bincount([gix[u] for u in z.guild],minlength=len(GUILDS));p[key]=(ids,a/len(z))
 # Frozen floral / climate measurements are optional additions, never selection gates.
 w=pd.read_csv(P/'restore_v211/v211_owner/macro_context_updated.csv.gz',low_memory=False);w=w[w.between.eq(0)].copy()
 c=pd.read_csv(P/'restore_v213/paired.csv.gz',low_memory=False);c=c.rename(columns={'ia':'i','ib':'j'});c['between']=1
 zz=pd.concat([w[['i','j','sa','sb','climate_res','log_cells','phylo_strict','patristic']+AX],c[['i','j','sa','sb','climate_res','log_cells','phylo_strict','patristic']+AX]],ignore_index=True)
 optional={tuple(sorted([(s.i,s.sa),(s.j,s.sb)])):{k:getattr(s,k) for k in ['climate_res','log_cells','phylo_strict','patristic']+AX} for s in zz.itertuples(index=False)}
 @functools.lru_cache(maxsize=None)
 def null(i,j,ge,a,b):
  aa=pools[i,ge][1];bb=pools[j,ge][1]
  if min(aa.sum()-a,bb.sum()-b)<0:return np.nan
  seed=int.from_bytes(hashlib.sha256(f'{i}|{j}|{ge}|{a}|{b}'.encode()).digest()[:8],'little')
  rng=np.random.default_rng(seed)
  x=rng.multivariate_hypergeometric(aa,a,size=512)/a;y=rng.multivariate_hypergeometric(bb,b,size=512)/b
  return float(np.mean(.5*np.sum((np.sqrt(x)-np.sqrt(y))**2,axis=1)))
 @functools.lru_cache(maxsize=None)
 def overlap_null(i,j,ge,a,b,k):
  # Uniform conditional sampling from each nonfocal pool given the observed
  # exact identity overlap. For different pools, reject extra overlap rather
  # than independently sampling the two profiles and confounding identity.
  A=pools[i,ge][0];B=pools[j,ge][0];C=A&B
  if len(A)<a or len(B)<b or len(C)<k or k>min(a,b) or len(A|B)<a+b-k:return np.nan
  seed=int.from_bytes(hashlib.sha256(f'overlap|{i}|{j}|{ge}|{a}|{b}|{k}'.encode()).digest()[:8],'little');rng=np.random.default_rng(seed)
  aa=np.array([gix[reg[v]] for v in sorted(A)],dtype=int)
  if i==j:
   # Assign shared and distinct visitors jointly without replacement; guilds
   # are randomized only across actual eligible identities.
   if len(A)<a+b-k:return np.nan
   total=np.bincount(aa,minlength=len(GUILDS))
   h=rng.multivariate_hypergeometric(total,k,size=256) if k else np.zeros((256,len(GUILDS)),dtype=int)
   vals=[]
   for x in h:
    u=rng.multivariate_hypergeometric(total-x,a-k);y=rng.multivariate_hypergeometric(total-x-u,b-k)
    vals.append(distance((x+u)/a,(x+y)/b))
   return float(np.mean(vals))
  union=sorted(A|B);ix={s:j for j,s in enumerate(union)}
  av=np.array(sorted(ix[x] for x in A),dtype=int);bv=np.array(sorted(ix[x] for x in B),dtype=int);cv=np.array(sorted(ix[x] for x in C),dtype=int)
  gc=np.array([gix[reg[x]] for x in union],dtype=int);vals=[]
  for _ in range(2048):
   c=rng.choice(cv,k,replace=False) if k else np.empty(0,dtype=int)
   av0=av[~np.isin(av,c)] if k else av;bv0=bv[~np.isin(bv,c)] if k else bv
   u=rng.choice(av0,a-k,replace=False);v=rng.choice(bv0,b-k,replace=False)
   if np.intersect1d(u,v,assume_unique=True).size:continue
   x=np.bincount(gc[np.concatenate([c,u])],minlength=len(GUILDS))/a;y=np.bincount(gc[np.concatenate([c,v])],minlength=len(GUILDS))/b
   vals.append(distance(x,y))
   if len(vals)>=128:break
  return float(np.mean(vals)) if len(vals)>=64 else np.nan
 rr=[];groups=collections.defaultdict(list)
 for i,s in p:groups[geo.loc[i,'archipelago'],s.split()[0]].append((i,s))
 for (block,ge),v in groups.items():
  for (i,s),(j,u) in itertools.combinations(sorted(v),2):
   typ=geo.loc[i,'origin_manual'];typ2=geo.loc[j,'origin_manual']
   if (typ=='oceanic') != (typ2=='oceanic'):continue
   d=hav(loc.loc[i,['island_latitude','island_longitude']].to_numpy(float),loc.loc[j,['island_latitude','island_longitude']].to_numpy(float))
   if not np.isfinite(d) or d>1000:continue
   a,x=p[i,s];b,y=p[j,u];A,aa=pools[i,ge];B,bb=pools[j,ge]
   g=distance(x,y);expected=null(i,j,ge,len(a),len(b));conditional=overlap_null(i,j,ge,len(a),len(b),len(a&b))
   c0={'island_id':i+'|'+j,'genus':ge,'block':block,'i':i,'j':j,'sa':s,'sb':u,'between':int(i!=j),'conspecific':s==u,'strict':bool(s!=u and status[i,s] and status[j,u]),'disjoint':bool(s!=u and not (r[s]&r[u])),'origin':'oceanic' if typ==typ2=='oceanic' else 'continental','degree':min(len(a),len(b)),'log_degree':float(np.log1p(min(len(a),len(b)))),'log_degree_imbalance':abs(np.log1p(len(a))-np.log1p(len(b))),'guild':g,'identity':1-len(a&b)/len(a|b),'null_guild':expected,'preservation':expected-g,'conditional_null':conditional,'conditional_preservation':conditional-g,'pool_turnover':1-len(A&B)/len(A|B),'pool_guild_gap':distance(aa/aa.sum(),bb/bb.sum()),'log_distance':np.log1p(d)}
   for k in ['fd','pool_log_visitors','pool_coverage']:c0[k]=(cx[i,ge][k]+cx[j,ge][k])/2
   for k in gco:c0[k]=(gdf.loc[(i,ge),k]+gdf.loc[(j,ge),k])/2
   for k in ['outer_gap','nearest_island']:c0[k]=np.log1p(max(c0[k],0))
   c0.update(optional.get(((i,s),(j,u)),{}));rr.append(c0)
 q=pd.DataFrame(rr);assert not q.duplicated(['i','j','sa','sb']).any()
 q['floral_axes']=q[AX].notna().sum(axis=1);q['flower']=q[AX].mean(axis=1).where(q.floral_axes.ge(2));q['strict_ends']=q.strict.astype(float);q['oceanic']=q.origin.eq('oceanic').astype(float);q['diff_species']=(~q.conspecific).astype(float)
 q.to_csv(O/'direct215.csv.gz',index=False)
 models={};moments={};cover={};des={};focus=['fd','fd_distinct','pool_turnover','pool_guild_gap','fragment','climate_heterogeneity']
 def fit(tag,w,ys,xx):
  z=w.dropna(subset=ys+xx);cover[tag]=support(z);a,b=fit_multi(z,ys,xx,focus);models[tag]=a
  if b:moments[tag]=b
 def summary(z):
  return {**support(z),'mean_guild':float(z.guild.mean()) if len(z) else None,'mean_identity':float(z.identity.mean()) if len(z) else None,'mean_null':float(z.null_guild.mean()) if z.null_guild.notna().any() else None,'mean_preservation':float(z.preservation.mean()) if z.preservation.notna().any() else None}
 for m in [1,2,3]:
  for ori,d0 in [('all',q),('oceanic',q[q.origin.eq('oceanic')]),('continental',q[q.origin.eq('continental')])]:
   d0=d0[d0.degree.ge(m)]
   for scale,z in [('within',d0[d0.between.eq(0)]),('between',d0[d0.between.eq(1)])]:
    terms=['fd','pool_log_visitors','log_degree','log_degree_imbalance','fragment','climate_heterogeneity']+(['log_distance','pool_guild_gap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else [])
    for cls,w in [('congener',z[~z.conspecific]),('disjoint',z[z.disjoint]),('strict',z[z.strict]),('conspecific',z[z.conspecific])]:
     if scale=='within' and cls=='conspecific':continue
     tag=f'm{m}/{ori}/{scale}/{cls}'
     des[tag]=summary(w)
     for ys,nm in [(['guild','identity'],'guild_identity'),(['preservation','guild'],'null'),(['guild','flower'],'floral'),(['preservation','flower','climate_res'],'full')]:
      fit(tag+'/'+nm,w,ys,terms+(['log_cells'] if nm=='full' else []))
      if nm in ('guild_identity','null'):fit(tag+'/'+nm+'_reduced',w,ys,['fd','log_degree','pool_log_visitors']+(['log_distance','pool_guild_gap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else []))
   # Same island pair × genus direct internal references; only groups with BOTH types.
   z=d0[d0.between.eq(1)].copy()
   ctl=['fd','pool_log_visitors','fragment','climate_heterogeneity','log_distance','pool_guild_gap','oceanic']
   for mode in ['same_genus','other_genus']:
    for cls in ['congener','disjoint','strict']:
     targets=z[~z.conspecific] if cls=='congener' else z[z[cls]]
     ref=z[z.conspecific];out=[]
     for (ip,ge,bl),v in targets.groupby(['island_id','genus','block']):
      s=ref[(ref.island_id.eq(ip))&(ref.genus.eq(ge) if mode=='same_genus' else ref.genus.ne(ge))]
      if not len(s):continue
      # same target/ref observation depth: each target matches nearest degree
      # stratum, tolerance one natural-log unit on BOTH degree metrics
      dif=[]
      for a in v.itertuples(index=False):
       b=s[(s.log_degree-a.log_degree).abs().le(.7)&(s.log_degree_imbalance-a.log_degree_imbalance).abs().le(.7)]
       if not len(b):continue
       # equal reference genus weight in leave-genus-out benchmark
       b=b.groupby('genus')[['guild','identity','preservation','log_degree']].mean().mean()
       dif.append({'guild_excess':a.guild-b.guild,'identity_excess':a.identity-b.identity,'preservation_excess':a.preservation-b.preservation,'degree_diff':a.log_degree-b.log_degree,**{k:getattr(a,k) for k in ctl}})
      if not dif:continue
      out.append({'island_id':ip,'genus':ge,'block':bl,'n_target':len(dif),'n_ref':len(s),**pd.DataFrame(dif).mean().to_dict()})
     k=f'm{m}/{ori}/matched/{mode}/{cls}'
     if not out:des[k]={'units':0};continue
     w=pd.DataFrame(out)
     des[k]={**support(w),'target_pairs':int(w.n_target.sum()),'mean_guild_excess':float(w.guild_excess.mean()),'mean_identity_excess':float(w.identity_excess.mean()),'mean_preservation_excess':float(w.preservation_excess.mean()) if w.preservation_excess.notna().any() else None}
     fit(k+'/contrast',w,['guild_excess','identity_excess'],ctl+['degree_diff'])
     fit(k+'/null',w,['preservation_excess','guild_excess'],ctl+['degree_diff'])
     fit(k+'/contrast_reduced',w,['guild_excess','identity_excess'],['fd','pool_log_visitors','degree_diff','log_distance','pool_guild_gap']+(['oceanic'] if ori=='all' else []))
     if m==2 and ori=='oceanic':w.to_csv(O/f'matched_{mode}_{cls}.csv.gz',index=False)
  print(m,len(models),len(moments),flush=True)
 rec={'receipt':{'named_edges':len(l),'named_profiles':len(l[['island_id','species']].drop_duplicates()),'direct_carrier':support(q),'eligible_profiles':len(p),'fits':len(moments),'attempts':len(models)},'descriptive':des,'coverage':cover,'results':models,'moments':moments}
 (O/'conservation215.json.gz').write_bytes(gzip.compress(json.dumps(rec,allow_nan=False,separators=(',',':')).encode(),mtime=0));print(rec['receipt'],flush=True)
if __name__=='__main__':main()
