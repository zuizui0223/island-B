"""Field morphotaxon functional profiles and within/between-island macro comparisons.
Anonymous labels are local to one source network; never a global species ID.
Positive interactions only. A guild is a visitor functional-group proxy, not proof
of pollination efficiency. Named core and morphology-inclusive profiles separate."""
import pathlib,sys,itertools,collections,json,gzip,zipfile
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v208'))
import species_pairs208 as v
from new_sources import j
P=v.P;O=P/'v209_owner';O.mkdir(exist_ok=True)
K=v.K
def source_rows(n,reg):
 from integrate import GAL
 # Reuse previously source-verified localities and exact polygons.
 import importlib.util
 spec=importlib.util.spec_from_file_location('join199',R/'b_own_db_radiation_v199/join.py');q=importlib.util.module_from_spec(spec);spec.loader.exec_module(q)
 g=pd.read_csv(zipfile.ZipFile(P/'recovered_191/v191_gazetteer.zip').open('island_names.csv.gz'),compression='gzip',low_memory=False)
 ids={412:GAL[412][0],413:GAL[413][0],414:GAL[414][0],415:GAL[415][0],416:GAL[416][0],19:934815,20:3373059}
 z=g[g.geoname_id.isin(ids.values())][['geoname_id','latitude','longitude']].drop_duplicates().rename(columns={'geoname_id':'point_id'});assert not z.point_id.duplicated().any()
 a=pd.DataFrame([(k,*xy) for k,xy in q.LOC.items()],columns=['point_id','latitude','longitude'])
 a=pd.concat([a,z]);il=j.exact_points(a,P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg').set_index('point_id').island_id.to_dict()
 alias=pd.read_csv(P/'v191_aliases.csv')[['provided','resolved']].dropna().drop_duplicates();alias=alias[~alias.provided.duplicated(keep=False)].set_index('provided').resolved.to_dict()
 native=set(n.species)
 def accept(x):
  x=j.names(x);z=x.map(alias);return x.where(x.isin(native),z.where(z.isin(native)))
 def compiled(d,src):
  d=d.copy();d['species']=accept(d.plantgenus+' '+d.plantspecies);d['visitor']=j.names(d.pollinatorgenus+' '+d.pollinatorspecies)
  d['label']=d.pollinatororder.fillna('')+'|'+d.pollinatorgenus.fillna('')+'|'+d.pollinatorspecies.fillna('')
  d=d[d.label.str.replace('|','',regex=False).ne('')]
  # Only explicit named or family-based classifications; no assumed bee for Hymenoptera.
  d['guild']=[j.guild(o,g,f,reg.get(j.ident('visitor',vn)) if pd.notna(vn) else None) for o,g,f,vn in zip(d.pollinatororder,d.pollinatorgenus,d.pollinatorfamily,d.visitor)]
  d['survey']=src+':'+d.id_network.astype(str);d['source']=src;d['named']=d.visitor.notna()
  return d[['island_id','species','label','guild','survey','source','named']]
 d=pd.read_csv(P/'v198_sources/dore/network interaction data.txt',sep='\t',encoding='latin1',low_memory=False)
 z=pd.read_csv(P/'v199_sources/thebault/network interaction data.txt',sep='\t',encoding='latin1',low_memory=False)
 # Taxonomic family lookup only on unambiguous exact genus from source.
 ty=z[['pollinatorgenus','pollinatorfamily']].dropna().drop_duplicates();ty=ty[~ty.pollinatorgenus.duplicated(keep=False)].set_index('pollinatorgenus').pollinatorfamily
 d['pollinatorfamily']=d.pollinatorgenus.map(ty).fillna('')
 dm={6:'tenerife',40:'mauritius',41:'mauritius',34:'chiloe',346:'lesvos',408:'tenerife',409:'tenerife',410:'tenerife',411:'tenerife',75:'oahu',**{i:'mahe' for i in range(63,71)},**ids}
 d=d[d.id_network.isin(dm)].copy();d['island_id']=d.id_network.map(dm).map(il)
 z=z[z.id_network_aggreg.isin(q.MAP)].copy();z['island_id']=z.id_network_aggreg.map(q.MAP).map(il)
 x=pd.read_csv(P/'v202_owner/ogasawara_raw_positive.csv.gz',low_memory=False);x['label']=x.Poll_sp;x['survey']='Ogasawara:'+x.Island;x['source']='Ogasawara';x['named']=x.visitor.notna()
 w=pd.concat([compiled(d,'Dore'),compiled(z,'Thebault'),x[['island_id','species','label','guild','survey','source','named']]],ignore_index=True)
 w=w.dropna(subset=['island_id','species','label']).merge(n[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one').drop_duplicates(['island_id','species','survey','label','guild'])
 # Conflicting guilds for same operational label in survey rejected.
 t=w[['survey','label','guild']].drop_duplicates();t=t[t.guild.ne('unresolved')];conf=t[t.duplicated(['survey','label'],keep=False)][['survey','label']].drop_duplicates();w=w.merge(conf.assign(conflict=True),on=['survey','label'],how='left');w.loc[w.conflict.eq(True),'guild']='unresolved';w=w.drop(columns='conflict')
 rec={}
 for s,t in w.groupby('source'):
  k=t[t.guild.ne('unresolved')]
  rec[s]={'positive_native_local_edges':len(t),'classified_edges':len(k),'anonymous_classified_edges':int((~k.named).sum()),'plant_island_profiles':len(k[['island_id','species']].drop_duplicates()),'islands':k.island_id.nunique(),'surveys':k.survey.nunique()}
 w.to_csv(O/'survey_local_edges.csv.gz',index=False)
 return w,rec
def profile(w,degree):
 out=[]
 for (i,s,source,survey),t in w.groupby(['island_id','species','source','survey']):
  a=t[['label','guild']].drop_duplicates();z=a[a.guild.ne('unresolved')]
  if len(z)<degree or len(z)/len(a)<.5:continue
  g=z.guild.value_counts(normalize=True).to_dict();out.append((i,s,source,survey,len(z),g))
 return out
def mix(rows):
 by=collections.defaultdict(list)
 for i,s,source,survey,d,g in rows:by[i,s,source].append((d,g))
 groups=collections.defaultdict(list)
 for (i,s,source),vs in by.items():
  z=collections.Counter()
  for d,g in vs:
   for k,x in g.items():z[k]+=x/len(vs)
  groups[i,s].append((float(np.mean([d for d,g in vs])),dict(z)))
 result={}
 for key,vs in groups.items():
  z=collections.Counter()
  for d,g in vs:
   for k,x in g.items():z[k]+=x/len(vs)
  result[key]=(float(np.mean([d for d,g in vs])),dict(z))
 return result
def js(a,b):return .5*sum((np.sqrt(a.get(k,0))-np.sqrt(b.get(k,0)))**2 for k in a.keys()|b.keys())
def main():
 n,l,reg=v.load();print('named core',len(l),flush=True)
 w,rec=source_rows(n,reg);print(rec,flush=True)
 c,env,cl=v.climate(n);cv=c.set_index(['island_id','species'])[env].to_dict('index');rv=c.set_index(['island_id','species'])[[e+'_res' for e in env]].to_dict('index');cells=c.set_index(['island_id','species']).n_cells.to_dict()
 # Use same non-focal genus named context as v208, without introducing anonymous IDs there.
 cx=v.pool_context(n,l,reg);cx=cx[cx.plants.ge(5)&cx.genera.ge(3)&cx.visitors.ge(8)&cx.links.ge(10)&cx.pool_classified.ge(.5)].copy();cx['fd']=1-cx.pool_simp
 b=v.context(n,v.portfolio(l,reg),3,2);cx=cx.merge(b[['island_id','genus','local_backup']],on=['island_id','genus'],how='left')
 af=v.af_context(n,v.readtraits()['combined_bag_cross'],'af',5,3);cx['af']=pd.MultiIndex.from_frame(cx[['island_id','genus']]).map(af)
 geo=pd.read_csv(P/'v190_macro.csv.gz',low_memory=False);geo=geo[geo.panel.eq('full')][['island_id','genus','area','outer_gap','nearest_island','fragment','climate_heterogeneity','relief']]
 cx=cx.merge(geo,on=['island_id','genus'],how='left',validate='one_to_one').set_index(['island_id','genus']).to_dict('index')
 o=pd.read_csv(P/'v207_owner/origin_crosswalk.csv').dropna(subset=['archipelago','origin_manual']).set_index('island_id');o=o[o.archipelago.str.strip().ne('')]
 g=pd.read_csv(P/'corrected_geo.csv').drop_duplicates('island_id').set_index('island_id')
 st=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'});st=st[st.origin_status.eq('native')&st.endemic_status.isin(['endemic','nonendemic'])][['island_id','species','endemic_status']].drop_duplicates()
 ranges=n.groupby('species').island_id.agg(set).to_dict();a=n.merge(st,on=['island_id','species'],validate='one_to_one');a['strict']=a.endemic_status.eq('endemic')&a.species.map(lambda s:len(ranges[s])==1);a['arch']=a.island_id.map(o.archipelago)
 # Core counted named taxa once across sources; survey profiles use separate
 # operational labels and equal survey then compilation weights (not independent samples).
 core=l.assign(label=l.visitor_key,guild=l.visitor_key.map(reg).fillna('unresolved'),source='Named',survey='Named')
 F,_,_=v.src();res={};mom={};sup={};counts={}
 for m in [1,2,3]:
  pr=profile(core,m);sr=profile(w,m)
  modes={'named':mix(pr),'expanded':mix(pr+sr),'survey_only':mix(sr),'without_dore':mix(pr+[r for r in sr if r[2]!='Dore']),'without_thebault':mix(pr+[r for r in sr if r[2]!='Thebault'])}
  names=set().union(*[set(x) for x in modes.values()])
  # Require measured climate and observed profile before constructing pairs.
  u=a[a.arch.notna()].copy();u=u[pd.MultiIndex.from_frame(u[['island_id','species']]).isin(names&set(cv))]
  rows=[]
  for (arch,gen),q in u.groupby(['arch','genus']):
   for (i,sa,aa),(k,sb,bb) in itertools.combinations(q[['island_id','species','strict']].itertuples(index=False,name=None),2):
    if i not in g.index or k not in g.index or (i,gen) not in cx or (k,gen) not in cx:continue
    if (k,sb)<(i,sa):i,k,sa,sb,aa,bb=k,i,sb,sa,bb,aa
    dist=0 if i==k else v.hav(g.loc[i,['island_latitude','island_longitude']].to_numpy(float),g.loc[k,['island_latitude','island_longitude']].to_numpy(float))
    if not np.isfinite(dist) or dist>1000:continue
    x,y=cx[i,gen],cx[k,gen];origin='oceanic' if o.loc[i,'origin_manual']==o.loc[k,'origin_manual']=='oceanic' else ('continental' if o.loc[i,'origin_manual']!='oceanic' and o.loc[k,'origin_manual']!='oceanic' else 'mixed')
    e0,e1=(i,sa),(k,sb);r=dict(island_id=i+'|'+k,genus=gen,block=arch,origin=origin,sa=sa,sb=sb,between=int(i!=k),conspecific=sa==sb,strict=bool(aa and bb and sa!=sb),disjoint=not bool(ranges[sa]&ranges[sb]),log_distance=np.log1p(dist),log_cells=np.log1p(min(cells[e0],cells[e1])))
    r['climate']=np.log1p(sum((cv[e0][e]-cv[e1][e])**2 for e in env));r['climate_res']=np.log1p(sum((rv[e0][e+'_res']-rv[e1][e+'_res'])**2 for e in env))
    for t in ['fd','local_backup','af','pool_log_visitors','area','outer_gap','nearest_island','fragment','climate_heterogeneity','relief']:r[t]=(x[t]+y[t])/2
    for t in ['outer_gap','nearest_island']:r[t]=np.log1p(max(r[t],0))
    r['fd_between']=r['fd']*r['between']
    for mode,p in modes.items():
     if e0 in p and e1 in p:
      d1,h1=p[e0];d2,h2=p[e1];r['guild_'+mode]=js(h1,h2);r['degree_'+mode]=np.log1p(min(d1,d2))
    rows.append(r)
  q=pd.DataFrame(rows)
  for t in ['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class']:q[t]=v.gaps(q,*F[t])
  q.to_csv(O/f'pairs_m{m}.csv.gz',index=False);counts[str(m)]={'profiles':{k:len(p) for k,p in modes.items()},'pairs':len(q)}
  def fit(key,z,ys,tt):
   z=z.dropna(subset=ys+tt);sup[key]=v.support(z);a,b=v.fit_multi(z,ys,tt,['fd','between','fd_between','af','local_backup']);res[key]=a
   if b is not None:mom[key]=b
  for origin in ['all','oceanic','continental']:
   w0=q if origin=='all' else q[q.origin.eq(origin)]
   for mode in modes:
    y='guild_'+mode;d='degree_'+mode
    for scope,w1 in [('distinct',w0[~w0.conspecific]),('strict',w0[w0.strict])]:
     for geo,w2 in [('within',w1[w1.between.eq(0)]),('between',w1[w1.between.eq(1)]),('both',w1)]:
      key=f'm{m}/{origin}/{mode}/{scope}/{geo}';z=w2.dropna(subset=[y,'climate_res']);sup[key]=v.support(z)
      tt=['fd','pool_log_visitors',d,'log_cells']+(['log_distance'] if geo=='between' else ['between','fd_between','log_distance'] if geo=='both' else [])
      fit(key+'/simple',z,[y,'climate_res'],['fd'])
      fit(key+'/adjusted',z,[y,'climate_res'],tt)
      if mode in ['named','expanded'] and scope=='distinct':
       fit(key+'/geo',z,[y,'climate_res'],tt+['fragment','climate_heterogeneity','outer_gap','nearest_island'])
       fit(key+'/assurance',z,[y,'climate_res'],tt+['af','local_backup'])
       for fl in ['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class']:
        fit(key+'/'+fl,z,[y,fl,'climate_res'],tt)
      if mode=='expanded':
       fit(key+'/matched_named',z,[y,'guild_named','climate_res'],tt+['degree_named'])
  print('m',m,counts[str(m)],flush=True)
 out={'source':rec,'climate':cl,'counts':counts,'support':sup,'results':res,'moments':mom}
 (O/'results.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':')).encode(),mtime=0))
 print('complete',len(mom),flush=True)
if __name__=='__main__':main()
