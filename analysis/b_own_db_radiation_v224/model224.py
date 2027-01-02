"""Explicit opportunity-versus-sorting decomposition of observed visitation.
The local non-focal pool excludes the full focal genus. Exact finite-pool
hypergeometric expectations hold each focal plant's observed visitor degree
fixed. No missing interactions are interpreted as absences.
"""
from pathlib import Path
import sys,itertools,hashlib,json,gzip
from functools import lru_cache
import numpy as np,pandas as pd
from scipy.stats import hypergeom
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v224_owner';O.mkdir(exist_ok=True)
for v in ['221','220','216','193']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from rates221 import geo_data,getclim,ENV,G,trait_maps
from model220 import fit,support,summary
from tree221 import Tree
from point_join import exact_points
G=G+['flower_visiting_reptiles']
COLS=['island_id','species','genus','visitor_key','guild']
KEY=COLS[:2]+['visitor_key']
def visitor_guild(s):
 s=str(s)
 if 'Bombus' in s:return 'bombus'
 if any(x in s for x in ['Apidae','Halictidae','Megachilidae','Colletidae','Andrenidae','Melittidae','Stenotritidae','Anthophila']):return 'non_bombus_bees'
 for x,k in [('Diptera','diptera'),('Lepidoptera','lepidoptera'),('Coleoptera','beetle'),('Hymenoptera','nonbee_hymenoptera'),('Aves','flower_visiting_birds'),('Chiroptera','flower_visiting_bats'),('Mammalia','mammal'),('Squamata','flower_visiting_reptiles')]:
  if x in s:return k
 return None
def acquire_join(n,g):
 files=list((P/'v224_sources/globi').glob('*.csv'))
 if not files:return pd.DataFrame(columns=COLS),{'files':0,'raw':0}
 z=pd.concat([pd.read_csv(f,low_memory=False) for f in files],ignore_index=True)
 raw=len(z);nonempty=int(z.source_taxon_name.notna().sum())
 z=z[z.interaction_type.isin(['visitsFlowersOf','pollinates','http://purl.obolibrary.org/obo/RO_0002622','http://purl.obolibrary.org/obo/RO_0002455'])]
 for c in ['latitude','longitude']:z[c]=pd.to_numeric(z[c],errors='coerce')
 z=z.dropna(subset=['latitude','longitude','target_taxon_name','source_taxon_name'])
 z['species']=z.target_taxon_name.astype(str).str.strip();z['visitor_name']=z.source_taxon_name.astype(str).str.strip()
 z=z[z.species.str.fullmatch(r'[A-Z][a-z-]+ [a-z-]+')&z.visitor_name.str.fullmatch(r'[A-Z][a-z-]+ [a-z-]+')&z.species.isin(n.species)].copy()
 z['guild']=z.source_taxon_path.map(visitor_guild);z=z[z.guild.notna()].copy()
 z=z.reset_index(drop=True);z['point_id']=z.index
 xy=exact_points(z[['point_id','longitude','latitude']],P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
 z=z.merge(xy,on='point_id',validate='one_to_one')
 z=z[z.island_id.isin(g.island_id)].merge(n[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one')
 z['visitor_key']=z.visitor_name.map(lambda s:hashlib.sha256(('visitor:'+s).encode()).hexdigest())
 z.to_csv(O/'globi224_joined.csv.gz',index=False)
 return z[COLS].drop_duplicates(),{'files':len(files),'raw':raw,'raw_nonempty':nonempty,'matched':len(z[KEY].drop_duplicates()),'matched_islands':int(z.island_id.nunique())}
def hell(a,b):return float(1-np.sqrt(a*b).sum())
def esqrt(counts,d):
 N=int(sum(counts))
 if d<1 or d>N:return None
 # exact expectation: marginal count per guild is hypergeometric.
 return np.array([np.dot(np.sqrt(np.arange(min(k,d)+1)/d),hypergeom.pmf(np.arange(min(k,d)+1),N,int(k),d)) for k in counts])
def popstat(x,d):
 # Variance of sample mean from SRS without replacement, including finite size.
 if d<1 or d>len(x):return None
 return np.mean(x),np.var(x,ddof=1)*(1-d/len(x))/d
def main():
 n=pd.read_csv(P/'v216_owner/native216.csv.gz');g,_=geo_data();geo=g.set_index('island_id')
 n=n.merge(g[['island_id','archipelago','ori','reg']],on='island_id',validate='many_to_one')
 base=pd.read_csv(P/'v222_owner/named_expanded222.csv.gz')[COLS]
 extra,receipt=acquire_join(n,g)
 l=pd.concat([base,extra],ignore_index=True).drop_duplicates()
 conflicts=l[['visitor_key','guild']].drop_duplicates();bad=set(conflicts[conflicts.visitor_key.duplicated(False)].visitor_key)
 l=l[~l.visitor_key.isin(bad)&l.guild.isin(G)].copy()
 l=l.merge(n[['island_id','species','status_known','strict','reg']],on=['island_id','species'],validate='many_to_one')
 receipt.update({'base_links':len(base),'new_unique_keys':int(len(l[KEY].drop_duplicates().merge(base[KEY].drop_duplicates(),on=KEY,how='left',indicator=True).query("_merge=='left_only'"))),'links':len(l),'plant_island_profiles':int(l[['island_id','species']].drop_duplicates().shape[0]),'islands':int(l.island_id.nunique()),'blocks':int(l.reg.nunique()),'conflicting_visitor_keys':len(bad)})
 l.to_csv(O/'named224.csv.gz',index=False)
 vv=l.groupby(['island_id','species']).visitor_key.agg(set).to_dict()
 ct=l.groupby(['island_id','species','guild']).visitor_key.nunique().unstack(fill_value=0).reindex(columns=G,fill_value=0)
 prop=ct.div(ct.sum(axis=1),axis=0);pr=dict(zip(prop.index,prop.to_numpy()))
 it=pd.read_csv(P/'restore_v202/v202_owner/recorded_bee_itd_traits.csv.gz').drop_duplicates('visitor_key');it=it[it.value.gt(0)];it=dict(zip(it.visitor_key,np.log(it.value)))
 bis=l[l.guild.isin(['bombus','non_bombus_bees'])];bees=bis.groupby(['island_id','species']).visitor_key.agg(set).to_dict()
 ls={i:w for i,w in l.groupby('island_id')}
 @lru_cache(None)
 def pool(i,gen):
  w=ls[i];w=w[w.genus.ne(gen)];v=w[['visitor_key','guild']].drop_duplicates().sort_values('visitor_key')
  if len(v)<8 or w.genus.nunique()<3 or w.species.nunique()<5 or len(w)<10:return None
  c=v.guild.value_counts().reindex(G,fill_value=0).to_numpy()
  s=set(v.visitor_key)
  m=np.array([it[x] for x in sorted(s) if x in it])
  return {'c':c,'s':s,'v':v,'m':m,'fd':1-np.sum(c*(c-1))/(len(v)*(len(v)-1)),'rich':np.log1p(len(v)),'bird':c[G.index('flower_visiting_birds')]/len(v),'logpoolplants':np.log1p(w.species.nunique()),'weight':w.groupby('visitor_key').species.nunique().reindex(v.visitor_key).to_numpy(float)}
 @lru_cache(None)
 def expectations(i,gen,d):
  p=pool(i,gen)
  if p is None:return None
  return esqrt(p['c'],d)
 # Alternative link-prevalence weighted null: exponential-race weighted sampling
 # without replacement. Seed by exact pool label and degree, separate streams
 # for each pair endpoint. 256 draws, no outcome information. Cached.
 @lru_cache(None)
 def weighted(i,gen,d,side):
  p=pool(i,gen)
  if p is None or d>len(p['s']):return None
  seed=int.from_bytes(hashlib.sha256(f'{i}|{gen}|{d}|{side}|224'.encode()).digest()[:8],'little')
  rng=np.random.default_rng(seed);W=p['weight'];N=len(W)
  a=rng.exponential(size=(256,N))/W[None,:]
  ix=np.argpartition(a,d-1,axis=1)[:,:d]
  codes=pd.Categorical(p['v'].guild,categories=G).codes
  fs=np.stack([(codes[ix]==j).mean(axis=1) for j in range(len(G))],axis=1)
  return np.sqrt(fs).mean(axis=0)
 c500,c1000=getclim();clim=c1000.set_index(['island_id','species'])[[e+'_res' for e in ENV]].to_dict('index')
 m,_,_=trait_maps();a=['flower_primary_color','floral_symmetry'];sig={s:tuple(m[k][s] for k in a) for s in set(m[a[0]])&set(m[a[1]])}
 def flower(s,t):
  if s not in sig or t not in sig:return np.nan
  return float(np.mean([1-len(set(a.split('|'))&set(b.split('|')))/len(set(a.split('|'))|set(b.split('|'))) for a,b in zip(sig[s],sig[t])]))
 native=set(zip(n.island_id,n.species));tree=Tree(P/'v221_trees/GBOTB.tre')
 d=n[n.status_known&n.species.isin(tree.tips)&pd.MultiIndex.from_frame(n[['island_id','species']]).isin(prop.index)]
 rows=[]
 for (reg,gen),w in d.groupby(['reg','genus']):
  for x,y in itertools.combinations(w.itertuples(index=False),2):
   i,j=x.island_id,y.island_id;s,t=x.species,y.species
   if (i,s)>(j,t):i,j,s,t=j,i,t,s;x,y=y,x
   if s==t and i==j:continue
   g1,g2=geo.loc[i],geo.loc[j];u,v=vv[i,s],vv[j,t];d1,d2=len(u),len(v);p,q=pool(i,gen),pool(j,gen)
   cx,cy=clim.get((i,s)),clim.get((j,t))
   cd=float(np.mean([(cx[e+'_res']-cy[e+'_res'])**2 for e in ENV])) if cx is not None and cy is not None else np.nan
   lat1,lat2=np.radians([g1.island_latitude,g2.island_latitude]);dlon=np.radians(g2.island_longitude-g1.island_longitude)
   dist=6371*2*np.arcsin(min(1,np.sqrt(np.sin((lat1-lat2)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin(dlon/2)**2)))
   z=dict(block=g1.archipelago,origin=g1.ori,consensus=bool(g1.origin_gift=='oceanic' and g2.origin_gift=='oceanic' and g1.origin_manual=='oceanic' and g2.origin_manual=='oceanic'),genus=gen,pair=i+'|'+j,i=i,j=j,sa=s,sb=t,between=i!=j,conspecific=s==t,strict=float(x.strict and y.strict),disjoint=float(i!=j and (j,s) not in native and (i,t) not in native),guild=hell(pr[i,s],pr[j,t]),identity=1-2*len(u&v)/(d1+d2),flower=flower(s,t),clim=cd,degree=np.log1p(min(d1,d2)),imbalance=abs(np.log1p(d1)-np.log1p(d2)),min_degree=min(d1,d2),area=(g1.area+g2.area)/2,outer=(g1.outer+g2.outer)/2,frag250=(g1.frag250+g2.frag250)/2,frag500=(g1.frag500+g2.frag500)/2,het=(g1.het+g2.het)/2,dist=np.log1p(dist),oceanic=float(g1.ori=='oceanic'))
   if p and q:
    z.update(fd=(p['fd']+q['fd'])/2,poolrich=(p['rich']+q['rich'])/2,poolplants=(p['logpoolplants']+q['logpoolplants'])/2,bird=(p['bird']+q['bird'])/2,poolgap=.5*sum(abs(p['c']/sum(p['c'])-q['c']/sum(q['c']))))
    ea,eb=expectations(i,gen,d1),expectations(j,gen,d2)
    if ea is not None and eb is not None:
     e=1-np.dot(ea,eb);wa,wb=weighted(i,gen,d1,0),weighted(j,gen,d2,1)
     ww=1-np.dot(wa,wb)
     en=1-2*len(p['s']&q['s'])*(d1/len(p['s']))*(d2/len(q['s']))/(d1+d2)
     z.update(null_guild=e,excess=z['guild']-e,weighted_null=ww,weighted_excess=z['guild']-ww,null_identity=en,identity_excess=z['identity']-en)
    bu,bv=bees.get((i,s),set()),bees.get((j,t),set());ma=np.array([it[k] for k in sorted(bu) if k in it]);mb=np.array([it[k] for k in sorted(bv) if k in it])
    if len(ma)>=1 and len(mb)>=1 and len(ma)>=len(bu)*.5 and len(mb)>=len(bv)*.5 and len(p['m'])>=5 and len(q['m'])>=5:
     pa,pb=popstat(p['m'],len(ma)),popstat(q['m'],len(mb))
     if pa is not None and pb is not None:
      D=(ma.mean()-mb.mean())**2;E=(pa[0]-pb[0])**2+pa[1]+pb[1]
      z.update(itd=D,itd_null=E,itd_excess=D-E,itd_min=min(len(ma),len(mb)),itd_pool=(pa[0]+pb[0])/2,itd_pool_sd=(np.std(p['m'])+np.std(q['m']))/2,itd_pool_gap=abs(pa[0]-pb[0]),itd_degree=np.log1p(min(len(ma),len(mb))))
   rows.append(z)
 d=pd.DataFrame(rows);non=d[~d.conspecific].copy()
 age,sis=tree.pairage(non.sa,non.sb);non['age']=age;non['sister']=sis;non=non[non.age.gt(.001)].copy()
 non['logage']=np.log(non.age)
 for lab,den in [('BM',2*non.age),('OU10',-np.expm1(-2*np.log(2)/10*non.age)/(np.log(2)/10))]:
  non['guild_'+lab]=np.log1p(2*non.guild/den);non['null_'+lab]=np.log1p(2*non.null_guild/den);non['excess_'+lab]=non['guild_'+lab]-non['null_'+lab];non['clim_'+lab]=np.log1p(non.clim/den)
 non.to_csv(O/'pairs224.csv.gz',index=False)
 d[d.conspecific].to_csv(O/'same_species224.csv.gz',index=False)
 fixed=pd.read_csv(P/'v221_owner/exclusive_sister_pairs.csv.gz').query("tree=='GBOTB'").copy()
 fixed['n1']=[len(vv.get((i,s),set())) for i,s in zip(fixed.i,fixed.sa)];fixed['n2']=[len(vv.get((i,s),set())) for i,s in zip(fixed.j,fixed.sb)]
 fixed['guild']=[hell(pr[i,s],pr[j,t]) if (i,s) in pr and (j,t) in pr else np.nan for i,j,s,t in zip(fixed.i,fixed.j,fixed.sa,fixed.sb)]
 fixed.to_csv(O/'fixed224.csv.gz',index=False)
 receipt.update({'dated_pairs':len(non),'conspecific_rows':int(d.conspecific.sum()),'fixed_sisters_both':int(fixed.guild.notna().sum()),'fixed_sisters_both2':int((fixed.n1.ge(2)&fixed.n2.ge(2)).sum()),'fixed_sisters':len(fixed),'itd_matched_links':int(l.visitor_key.isin(it).sum()),'itd_pairs':int(non.itd.notna().sum())})
 models={};mom={};summ={}
 def add(tag,z,ys,xs,inter=[],within=False):
  w=z.dropna(subset=ys+xs).groupby(['block','origin','genus','pair','i','j'],as_index=False)[ys+xs].mean()
  r,mm=fit(w,ys,xs,inter,'pair',within=within);models[tag]=r
  if mm:mom[tag]=mm
 def describe(q,ys):
  q=q.dropna(subset=ys)
  if q.empty:return {'n':0}
  w=q.groupby(['block','genus','pair','i','j'],as_index=False)[ys].mean()
  return {'n':len(q),'summary':summary(w,ys),'strict_pairs':int(q.strict.sum()) if 'strict' in q else None}
 for ori,z in [('all',non),('oceanic',non[non.origin.eq('oceanic')]),('consensus',non[non.consensus])]:
  for scale,q0 in [('within',z[~z.between]),('between',z[z.between])]:
   for gate,q in [('all',q0),('both2',q0[q0.min_degree.ge(2)])]:
    if q.empty:continue
    tag=f'{ori}/{scale}/{gate}';sy=['guild','null_guild','excess','weighted_excess','identity','null_identity','identity_excess']
    summ[tag]=describe(q,sy)
    summ[tag+'/itd']=describe(q,['itd','itd_null','itd_excess'])
    summ[tag+'/itd2']=describe(q[q.itd_min.ge(2)],['itd','itd_null','itd_excess'])
    xs=['fd','poolrich','logage','degree','imbalance','area','outer','frag250','het']+(['dist','poolgap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else [])
    light=['fd','poolrich','logage','degree','area']+(['dist','poolgap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else [])
    for label,ys in [('decomposition',['strict','guild','null_guild','excess']),('weighted',['strict','guild','weighted_null','weighted_excess']),('identity',['strict','identity','null_identity','identity_excess']),('flower',['strict','excess','flower']),('BM',['strict','guild_BM','null_BM','excess_BM','clim_BM']),('OU10',['strict','guild_OU10','null_OU10','excess_OU10','clim_OU10'])]:
     for xxname,xx in [('full',xs),('reduced',light)]:
      add(tag+'/'+label+'/'+xxname,q,ys,xx)
     if label=='decomposition':
      add(tag+'/'+label+'/within_arch',q,ys,[x for x in xs if x!='oceanic'],within=True)
    # Direct functional size of observed bee partners: not pollen dispersal.
    for mtag,u in [('itd1',q[q.itd_min.ge(1)]),('itd2',q[q.itd_min.ge(2)])]:
     add(tag+'/'+mtag,u,['strict','itd','itd_null','itd_excess'],['itd_pool','itd_pool_sd','itd_degree','logage','area','frag250']+(['dist','itd_pool_gap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else []))
    # Binary long-distance-vector category in the nonfocal pool; not a range measurement.
    add(tag+'/bird_context',q,['strict','guild','excess'],['fd','poolrich','bird','logage','degree','frag250']+(['dist','poolgap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else []),[('bird','frag250')])
 # Same species versus different native congener in exactly the same island-pair/genus.
 ss=d[d.between&d.conspecific].copy();cross=non[non.between]
 matched=[]
 keys=['block','origin','genus','pair','i','j']
 for gate in [1,2]:
  a=ss[ss.min_degree.ge(gate)].dropna(subset=['guild','null_guild','excess','weighted_excess','identity','null_identity','identity_excess'])
  b=cross[cross.min_degree.ge(gate)].dropna(subset=['guild','null_guild','excess','weighted_excess','identity','null_identity','identity_excess'])
  yy=['guild','null_guild','excess','weighted_excess','identity','null_identity','identity_excess']
  for k,w in a.groupby(keys):
   # require comparison includes at least one of the same plants as a shared species
   p0=b[(b.pair==k[3])&(b.genus==k[2])&(b.sa.isin(w.sa)|b.sb.isin(w.sa))]
   if p0.empty:continue
   z=dict(zip(keys,k));z['gate']=gate;z['n_same']=len(w);z['n_diff']=len(p0)
   for y in yy:
    z['same_'+y]=w[y].mean();z['diff_'+y]=p0[y].mean();z['delta_'+y]=p0[y].mean()-w[y].mean()
   matched.append(z)
 ma=pd.DataFrame(matched);ma.to_csv(O/'matched_species224.csv.gz',index=False)
 if len(ma):
  for gt,u in ma.groupby('gate'):
   for ori,z in [('all',u),('oceanic',u[u.origin.eq('oceanic')])]:
    if len(z):summ[f'same_species_control/{ori}/{gt}']=summary(z,['delta_guild','delta_null_guild','delta_excess','delta_weighted_excess','delta_identity','delta_null_identity','delta_identity_excess'])
 val={'receipt':receipt,'summaries':summ,'models':models,'moments':mom}
 (O/'result224.json.gz').write_bytes(gzip.compress(json.dumps(val,allow_nan=False,separators=(',',':')).encode(),mtime=0));print('receipt',receipt,'models',len(mom),flush=True)
if __name__=='__main__':main()
