"""Resolve island native status using new public exact-entity GIFT checklists,
then recover previously excluded *observed local* interactions. New positive
range evidence can invalidate old single-island proxies; never infer absence
from a checklist omission. Source-local morphospecies kept separate."""
import pathlib,sys,json,zipfile,collections,itertools,hashlib,functools,re
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v215'));sys.path.insert(0,str(R/'b_own_db_radiation_v214'))
from conservation215 import hav,distance,GUILDS
from restore214 import P,ident,native
from integrate214 import named
from macro214 import support,pool_context
O=P/'v216_owner';O.mkdir(exist_ok=True)
KEY=['island_id','plant_key','visitor_key'];gix={k:i for i,k in enumerate(GUILDS)}
def main():
 n0=native(P)
 # Exact known eligible binomial roster. No new eligibility inferred from genus.
 with zipfile.ZipFile(P/'master.zip') as z:
  x=pd.read_csv(z.open(next(k for k in z.namelist() if k.endswith('/acquisition_status_by_species.csv.gz'))),compression='gzip',usecols=['accepted_species','angiosperm_analysis_eligible'])
 elig=set(x.loc[x.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
 geo=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').drop_duplicates('island_id').set_index('island_id')
 # Only exact public crosswalk entity names that identify ONE existing island.
 a=geo[geo.origin_manual.eq('oceanic')].reset_index();a=a[~a.geo_entity.duplicated(False)];name_id=a.set_index('geo_entity').island_id.to_dict()
 st=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'});st=st[st.species.isin(elig)].drop_duplicates(['island_id','species'])
 old_native=set(zip(n0.island_id,n0.species));old_status=st.set_index(['island_id','species']).origin_status.to_dict()
 old_known=st[st.origin_status.eq('native')&st.endemic_status.isin(['endemic','nonendemic'])].set_index(['island_id','species']).endemic_status.to_dict()
 old_range=n0.groupby('species').island_id.agg(set).to_dict()
 # Public GIFT source rows. Use native=1 with no uncertainty/questionable flag.
 meta=json.loads((R/'b_own_db_radiation_v216/gift_public_list_ids.json').read_text())
 b=[]
 lm={int(x['list_ID']):x for x in json.loads((P/'v216_sources/gift_bonin/lists.json').read_text())}
 for d in meta:
  p=P/'v216_gift'/f"list_{d['list_ID']}.json"
  if not p.exists():p=P/'v216_retry'/p.name
  i=name_id.get(d['geo_entity'])
  if not p.exists() or not i:continue
  t=pd.DataFrame(json.loads(p.read_text()))
  if not {'work_species','native','endemic_list','questionable','quest_native','quest_end_list'}<=set(t):continue
  t=t[t.work_species.isin(elig)&t.questionable.isna()&t.quest_native.isna()&t.native.eq(1)].copy()
  for u in t.itertuples(index=False):
   b.append((i,u.work_species,int(d['list_ID']),bool(u.endemic_list==1 and pd.isna(u.quest_end_list)),bool(u.endemic_list in (0,1) and pd.isna(u.quest_end_list) and (u.endemic_list==1 or lm[int(d['list_ID'])].get('end_list')==1))))
 gift=pd.DataFrame(b,columns=['island_id','species','list_id','single_positive','single_known']).drop_duplicates()
 gp=gift.groupby(['island_id','species']).agg(single_positive=('single_positive','any'),single_known=('single_known','any'),sources=('list_id','nunique')).reset_index()
 # Do not overwrite explicit old non-native evidence; mark conflict.
 gp['old_status']=[old_status.get((i,s),'absent') for i,s in zip(gp.island_id,gp.species)]
 conflict=gp[~gp.old_status.isin(['absent','unresolved','native'])]
 gp=gp[gp.old_status.isin(['absent','unresolved','native'])].copy()
 new_native=set(zip(gp.island_id,gp.species))-old_native
 known={**old_known}
 for u in gp.itertuples(index=False):
  if u.single_known and (u.island_id,u.species) not in known:known[u.island_id,u.species]='single_positive' if u.single_positive else 'single_not_indicated'
 # Official Bonin checklist positive endemic range, independently checked by island names.
 bonin=pd.read_csv(O/'bonin_endemic_status.csv.gz')
 mp={'Chichi':'Chichi-jima, Bonin','Ani':'Ani-jima','Haha':'Haha-jima'}
 pos_pdf=set();pdfsingle=set()
 for u in bonin.itertuples(index=False):
  if u.species not in elig:continue
  for key,place in mp.items():
   i=name_id.get(place)
   if i and getattr(u,key) and old_status.get((i,u.species),'absent') in ['native','unresolved','absent']:
    pos_pdf.add((i,u.species));known[i,u.species]='single_positive' if u.single else 'archipelago_endemic'
    if u.single:pdfsingle.add((i,u.species))
 full_native=old_native|new_native|pos_pdf
 n=pd.DataFrame(sorted(full_native),columns=['island_id','species']);n['genus']=n.species.str.split().str[0];n['plant_key']=n.species.map(lambda s:ident('plant',s))
 rr=n.groupby('species').island_id.agg(set).to_dict()
 single_gift=set(zip(gp[gp.single_positive].island_id,gp[gp.single_positive].species))
 strict0={k for k,v in old_known.items() if v=='endemic' and len(old_range[k[1]])==1}
 strict_conflict={k for k in single_gift|pdfsingle if old_known.get(k)=='nonendemic'}
 strict={k for k in strict0|single_gift|pdfsingle if len(rr.get(k[1],set()))==1 and k not in strict_conflict}
 # Don't call strictly single-island if the authoritative Bonin PDF records multiple islands.
 for s in bonin.loc[~bonin.single,'species']:strict={k for k in strict if k[1]!=s}
 # Keep status eligibility independent of observing visits.
 known={k:v for k,v in known.items() if k in full_native}
 n['status_known']=[(i,s) in known for i,s in zip(n.island_id,n.species)]
 n['strict']=[(i,s) in strict for i,s in zip(n.island_id,n.species)]
 n.to_csv(O/'native216.csv.gz',index=False)
 # Restore raw observed local records, not global species co-occurrences.
 core=pd.read_csv(P/'v214_owner/named214.csv.gz',keep_default_na=False)
 x=pd.read_csv(P/'v215_owner/new_named215.csv.gz',keep_default_na=False);core=pd.concat([core,x[core.columns]],ignore_index=True).drop_duplicates(KEY)
 reg=json.loads((P/'v214_owner/registry214.json').read_text())
 raw=pd.read_csv(P/'restore_v183/v183_network/local.csv.gz',keep_default_na=False)
 nn=n[['island_id','plant_key','species','genus']];raw=raw.merge(nn,on=['island_id','plant_key'],validate='many_to_one');raw=raw[raw.plant_genus.eq(raw.genus)]
 # New exact native/resolved records from source-local IDs: named plants, named
 # visitors only in core; morphotypes used solely in the local sensitivity.
 d=pd.read_csv(P/'restore_v196/v196_owner/ogasawara_observed_source.csv.gz').dropna(subset=['plant'])
 d=d.rename(columns={'plant':'species'}).merge(n[['island_id','species','genus','plant_key']],on=['island_id','species'],validate='many_to_one')
 mapper={'Apoidea':'non_bombus_bees','Wasps':'nonbee_hymenoptera','Diptera':'diptera','Coleoptera':'beetle','Lepidoptera':'lepidoptera','Aves':'flower_visiting_birds'}
 d['guild']=d.Ord_Fam.map(mapper).fillna('unresolved');d['named']=d.visitor.notna()&d.visitor.fillna('').map(named);d['plant_genus']=d.genus;d['study']=ident('reference','10.5281/zenodo.19221853');d['provider']=ident('provider','Quitian2026');d['relation']='flower_visit'
 d['visitor_key']=[ident('visitor',v) if k else ident('Bonin2026_local',str(s)) for v,k,s in zip(d.visitor,d.named,d.Poll_sp)]
 d.to_csv(O/'bonin_augmented_local.csv.gz',index=False)
 c=pd.concat([core,raw[core.columns],d[d.named&d.guild.ne('unresolved')][core.columns]],ignore_index=True)
 # Classifications must agree. Existing unresolved records do not defeat a
 # supported guild, but conflicting supported records remain unresolved.
 g=pd.concat([pd.DataFrame(reg.items(),columns=['visitor_key','guild']),c[['visitor_key','guild']]]).drop_duplicates()
 g=g[g.guild.isin(GUILDS)];reg=g[~g.visitor_key.duplicated(False)].set_index('visitor_key').guild.to_dict()
 c=c.drop_duplicates(KEY);c['guild']=c.visitor_key.map(reg).fillna('unresolved')
 # Core includes some unresolved rows by design, but additional records are only classified.
 new=c.merge(core[KEY].assign(old=True),on=KEY,how='left');new=new[new.old.isna()&new.guild.isin(GUILDS)].drop(columns='old');l=pd.concat([core,new[core.columns]],ignore_index=True).drop_duplicates(KEY);l['guild']=l.visitor_key.map(reg).fillna('unresolved')
 l.to_csv(O/'named216.csv.gz',index=False);new.to_csv(O/'new_named216.csv.gz',index=False)
 gp.to_csv(O/'gift_positive_status.csv.gz',index=False)
 receipt={'gift_lists':int(gift.list_id.nunique()),'gift_islands':int(gp.island_id.nunique()),'gift_native_rows_unique':len(gp),'new_native_positive':len(new_native),'new_native_within_existing_roster':sum(k in old_status for k in new_native),'new_native_outside_island_roster':sum(k not in old_status for k in new_native),'conflicting_old_non_native':len(conflict),'strict_old':len(strict0),'strict_revised':len(strict),'strict_conflicting_positive':len(strict_conflict),'strict_old_removed':len(strict0-strict),'strict_new':len(strict-strict0),'named_core_before':len(core),'named_core_after':len(l),'new_named_links':len(new),'new_link_islands':new.island_id.nunique(),'new_profiles':len(set(zip(l.island_id,l.species))-set(zip(core.island_id,core.species))),'new_bonin_rows':len(d),'bonin_profiles':len(d[['island_id','species']].drop_duplicates()),'bonin_islands':d.island_id.nunique()}
 # Common island-level geometry is independent of whether a focal genus was
 # present in old climate-complete data. Retain frozen geography values.
 loc=pd.read_csv(P/'corrected_geo.csv').drop_duplicates('island_id').set_index('island_id')
 gg=pd.read_csv(P/'restore_v190/v190_macro.csv.gz',low_memory=False);gg=gg[gg.panel.eq('full')].drop_duplicates('island_id').set_index('island_id')
 gco=['area','fragment','climate_heterogeneity','outer_gap','nearest_island']
 oldpairs=pd.read_csv(P/'v215_owner/direct215.csv.gz',low_memory=False)
 oc={(r.i,r.sa,r.j,r.sb):r for r in oldpairs.itertuples(index=False)}
 def pairs(l,label):
  # Use common classified visitor gates and independent OTHER-genus pools.
  p0={};pools={};den=n.groupby('island_id').size().to_dict();gu=n.groupby(['island_id','genus']).size().to_dict()
  for i,w in l.groupby('island_id'):
   if i not in geo.index or i not in loc.index or pd.isna(geo.loc[i,'archipelago']) or not str(geo.loc[i,'archipelago']).strip():continue
   w=w.copy();w=w[w.guild.isin(GUILDS)]
   for g,v in w.groupby('genus'):
    o=w[w.genus.ne(g)].drop_duplicates('visitor_key');og=w[w.genus.ne(g)]
    if og.species.nunique()<5 or og.genus.nunique()<3 or len(o)<8 or len(og.drop_duplicates(['species','visitor_key']))<10:continue
    a=np.bincount([gix[z] for z in o.guild],minlength=len(GUILDS));ids=set(o.visitor_key)
    fd=1-float(np.sum(a*(a-1))/(len(o)*(len(o)-1)))
    pools[i,g]=(ids,a,fd,np.log1p(len(o)),og.species.nunique()/max(1,den.get(i,0)-gu.get((i,g),0)))
    for s,z in v.groupby('species'):
     u=z.drop_duplicates('visitor_key');a1=np.bincount([gix[e] for e in u.guild],minlength=len(GUILDS))
     if len(u):p0[i,s]=(set(u.visitor_key),a1/len(u))
  groups=collections.defaultdict(list)
  for i,s in p0:groups[geo.loc[i,'archipelago'],s.split()[0]].append((i,s))
  @functools.lru_cache(None)
  def exp(i,j,g,a,b):
   x=pools[i,g][1];y=pools[j,g][1]
   if a>x.sum() or b>y.sum():return np.nan
   seed=int.from_bytes(hashlib.sha256(f'{label}|{i}|{j}|{g}|{a}|{b}'.encode()).digest()[:8],'little');rng=np.random.default_rng(seed)
   u=rng.multivariate_hypergeometric(x,a,size=512)/a;v=rng.multivariate_hypergeometric(y,b,size=512)/b
   return float(np.mean(.5*np.sum((np.sqrt(u)-np.sqrt(v))**2,axis=1)))
  out=[]
  for (block,g),v in groups.items():
   for (i,s),(j,t) in itertools.combinations(sorted(v),2):
    a,b=p0[i,s];c,e=p0[j,t];orig=geo.loc[i,'origin_manual'];orig2=geo.loc[j,'origin_manual']
    if (orig=='oceanic')!=(orig2=='oceanic'):continue
    dd=hav(loc.loc[i,['island_latitude','island_longitude']].to_numpy(float),loc.loc[j,['island_latitude','island_longitude']].to_numpy(float))
    if not np.isfinite(dd) or dd>1000:continue
    A,x,fd,lvis,cov=pools[i,g];B,y,fd2,lvis2,cov2=pools[j,g];hyp=exp(i,j,g,len(a),len(c));obs=distance(b,e)
    z={'island_id':i+'|'+j,'i':i,'j':j,'sa':s,'sb':t,'genus':g,'block':block,'between':int(i!=j),'conspecific':s==t,'strict':s!=t and (i,s) in strict and (j,t) in strict,'disjoint':s!=t and not (rr[s]&rr[t]),'origin':'oceanic' if orig=='oceanic' else 'continental','degree':min(len(a),len(c)),'log_degree':np.log1p(min(len(a),len(c))),'log_degree_imbalance':abs(np.log1p(len(a))-np.log1p(len(c))),'guild':obs,'identity':1-len(a&c)/len(a|c) if label=='named' else np.nan,'null_guild':hyp,'preservation':hyp-obs,'pool_guild_gap':distance(x/x.sum(),y/y.sum()),'fd':(fd+fd2)/2,'pool_log_visitors':(lvis+lvis2)/2,'pool_coverage':(cov+cov2)/2,'log_distance':np.log1p(dd),'source_scope':label,'strict_known':((i,s) in known and (j,t) in known) or ((i,s) in known and (i,s) not in strict) or ((j,t) in known and (j,t) not in strict)}
    for k in gco:
     def val(ii):
      if ii in gg.index and np.isfinite(gg.loc[ii,k]):return gg.loc[ii,k]
      if k=='area' and np.isfinite(loc.loc[ii,'area_km2']) and loc.loc[ii,'area_km2']>0:return np.log(loc.loc[ii,'area_km2'])
      if k=='outer_gap':return loc.loc[ii,'log_distance_to_continent_km']
      return np.nan
     z[k]=(val(i)+val(j))/2
    for k in ['outer_gap','nearest_island']:z[k]=np.log1p(max(z[k],0))
    # Old optional climate/phylogeny data carried through only for exact pairs.
    old=oc.get((i,s,j,t))
    for k in ['climate_res','log_cells','phylo_strict','patristic']:
     z[k]=getattr(old,k,np.nan) if old else np.nan
    out.append(z)
  return pd.DataFrame(out)
 # Named core: keep unresolved classification coverage at >=50% per profile.
 total=l.groupby(['island_id','species']).visitor_key.nunique();cls=l[l.guild.isin(GUILDS)].groupby(['island_id','species']).visitor_key.nunique();qualified=set(cls[(cls/total.reindex(cls.index)).ge(.5)].index)
 # For focal eligibility only: retain other-genus positive records in pools.
 # Pair generator filters below with fixed qualification; pool does not lose confidence-gated species.
 q=pairs(l,'named');q=q[[((i,s) in qualified and (j,t) in qualified) for i,s,j,t in zip(q.i,q.sa,q.j,q.sb)]].copy()
 q.to_csv(O/'direct216_augmented.csv.gz',index=False)
 # Independently coded local source guild carrier; no identity sharing across
 # vegetation samples/regions and never counts toward the named core.
 f=d[d.guild.isin(GUILDS)][['island_id','species','genus','visitor_key','guild']].drop_duplicates()
 r=pd.read_csv(P/'v214_owner/tropical_local.csv.gz');r=r[r.guild.isin(GUILDS)][f.columns].drop_duplicates()
 loc0=pd.concat([pairs(f,'Bonin_source'),pairs(r,'tropical_source')],ignore_index=True)
 loc0.to_csv(O/'local216_pairs.csv.gz',index=False)
 # Recompute independent nonfocal pools for the fixed broad flora carrier.
 pc=pool_context(n,l,reg);pc=pc[pc.plants.ge(5)&pc.genera.ge(3)&pc.visitors.ge(8)&pc.links.ge(10)&pc.pool_classified.ge(.5)].copy();pc['fd']=1-pc.pool_simp
 cx=pc.set_index(['island_id','genus'])[['fd','pool_log_visitors','pool_coverage']].to_dict('index')
 w=pd.read_csv(P/'v214_owner/pairs214_m2.csv.gz',low_memory=False)
 w['strict']=[s!=t and (i,s) in strict and (j,t) in strict for i,s,j,t in zip(w.i,w.sa,w.j,w.sb)]
 w['disjoint']=[s!=t and not (rr.get(s,set())&rr.get(t,set())) for s,t in zip(w.sa,w.sb)]
 w['strict_known']=[((i,s) in known and (j,t) in known) or ((i,s) in known and (i,s) not in strict) or ((j,t) in known and (j,t) not in strict) for i,s,j,t in zip(w.i,w.sa,w.j,w.sb)]
 for k in ['fd','pool_log_visitors','pool_coverage']:
  w[k]=[(cx.get((i,g),{}).get(k,np.nan)+cx.get((j,g),{}).get(k,np.nan))/2 for i,j,g in zip(w.i,w.j,w.genus)]
 w.to_csv(O/'broad216_updated.csv.gz',index=False)
 receipt['broad_updated']=support(w);receipt['broad_updated_fd_pairs']=int(w.fd.notna().sum())
 receipt['new_carrier']=support(q);receipt['source_local_carrier']=support(loc0) if len(loc0) else None
 receipt['new_oceanic_between']={str(m):support(q[q.origin.eq('oceanic')&q.between.eq(1)&~q.conspecific&q.degree.ge(m)]) for m in [1,2]}
 receipt['source_local_by_block']={str(k):support(v) for k,v in loc0.groupby('block')}
 (O/'integration216.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
if __name__=='__main__':main()
