"""Direct observed plant visitor profiles vs endemic composition on the same measured
species set. Nonfocal context excludes the focal genus, including for categorical
autonomy. Original database categories and exact experimental bag/cross ratios
are distinct estimands. Extant richness is not a speciation rate."""
import pathlib,sys,collections,itertools,json,gzip
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v211'));sys.path.insert(0,str(R/'b_own_db_radiation_v209'))
from integrate211 import expanded,P
import geography209 as g
v=g.v
O=P/'v212_owner';O.mkdir(exist_ok=True)
n,l,reg=expanded()
geo=pd.read_csv(P/'v207_owner/origin_crosswalk.csv').set_index('island_id')
gdf=pd.read_csv(P/'v190_macro.csv.gz',low_memory=False);gdf=gdf[gdf.panel.eq('full')].set_index(['island_id','genus'])
base=pd.read_csv(P/'v211_owner/geometry_carrier.csv.gz',low_memory=False)
assert not base.duplicated(['island_id','genus']).any()
st=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
rng=st[st.origin_status.eq('native')].groupby('species').island_id.nunique()
a=st[st.origin_status.eq('native')&st.endemic_status.isin(['endemic','nonendemic'])][['island_id','species','endemic_status']].drop_duplicates()
assert not a.duplicated(['island_id','species']).any()
a['genus']=a.species.str.split().str[0];a['strict']=a.endemic_status.eq('endemic')&a.species.map(rng).eq(1);a['endemic']=a.endemic_status.eq('endemic')
status=a.set_index(['island_id','species'])
counts=a.groupby(['island_id','genus']).agg(roster_n=('species','size'),roster_endemic=('endemic','sum'),roster_strict=('strict','sum'))
src=pd.concat([pd.read_csv(P/'v209_owner/survey_local_edges.csv.gz'),pd.read_csv(P/'v211_owner/field_survey_local.csv.gz')],ignore_index=True)
if (O/'extra_survey_edges.csv.gz').exists():src=pd.concat([src,pd.read_csv(O/'extra_survey_edges.csv.gz')],ignore_index=True)
if (O/'extra_named_edges.csv.gz').exists():
 l=pd.concat([l,pd.read_csv(O/'extra_named_edges.csv.gz')],ignore_index=True).drop_duplicates(['island_id','plant_key','visitor_key'])
 tmp=l[['visitor_key','guild']].drop_duplicates();tmp=tmp[tmp.guild.ne('unresolved')&~tmp.visitor_key.duplicated(keep=False)];reg={**reg,**tmp.set_index('visitor_key').guild.to_dict()}
core=l.assign(label=l.visitor_key,guild=l.visitor_key.map(reg).fillna('unresolved'),source='Named',survey='Named')
cx=v.pool_context(n,l,reg);cx['fd']=1-cx.pool_simp
cx['standard']=cx.plants.ge(5)&cx.genera.ge(3)&cx.visitors.ge(8)&cx.links.ge(10)&cx.pool_classified.ge(.5)
cx['minimal']=cx.plants.ge(3)&cx.genera.ge(2)&cx.visitors.ge(4)&cx.links.ge(5)&cx.pool_classified.ge(.5)
cx=cx.set_index(['island_id','genus'])
tr=v.readtraits();context={}
for nm,fn in [('expanded_bag_cross','expanded_bag_cross'),('raz_bag_cross','raz_bag_cross'),('raz_fruit','raz_fruit'),('raz_seed','raz_seed')]:
 tr[nm]=pd.read_csv(O/(fn+'.csv.gz')).set_index('species').value
for k in ['original_auto','candidate_auto','combined_bag_cross','expanded_bag_cross','raz_bag_cross','raz_fruit','raz_seed','original_sc','candidate_sc']:
 for m in [3,5]:
  context[k+str(m)]=v.af_context(n,tr[k],'x',m,2 if m==3 else 3)
# Exact independent ratio support benchmark; categorical sensitivity on same rows.
for k,x in context.items():base[k]=pd.MultiIndex.from_frame(base[['island_id','genus']]).map(x)
# Refresh observed nonfocal FD on the frozen v211 matched climate species carrier.
for k in ['fd','pool_log_visitors']:base[k]=pd.MultiIndex.from_frame(base[['island_id','genus']]).map(cx[k])
c,env,cl=v.climate(n);cv=c.set_index(['island_id','species'])[[e+'_res' for e in env]].apply(lambda z:z.to_numpy(float),axis=1).to_dict();cells=c.set_index(['island_id','species']).n_cells.to_dict()
results={};mom={};support={};coverage={};car=[]
def fit(tag,w,ys,tt,focus,within=False):
 z=w.dropna(subset=ys+tt);r,b=v.fit_multi(z,ys,tt,focus,within=within);results[tag]=r
 support[tag]=dict(units=len(z),islands=z.island_id.nunique(),blocks=z.block.nunique(),strict_incidence=int(z.strict_n.sum()),measured_incidence=int(z.measured_n.sum()))
 if b is not None:mom[tag]=b
def origin_type(s):
 return 'oceanic' if s=='oceanic' else 'continental' if s in ['shelf','fragment','continental_other'] else 'unknown'
def cov(z):return dict(units=len(z),islands=z.island_id.nunique(),archipelagos=z.block.nunique(),measured_incidence=int(z.measured_n.sum()),strict_incidence=int(z.strict_n.sum()),endemic_incidence=int(z.endemic_n.sum()))
def models(z,tag,ys,terms):
 for scope in ['all','oceanic','continental','all_including_unknown']:
  if scope=='all_including_unknown' and not z.origin.eq('unknown').any():continue
  w=z[z.origin.ne('unknown')] if scope=='all' else z if scope=='all_including_unknown' else z[z.origin.eq(scope)]
  if not len(w):continue
  key=tag+'/'+scope;coverage[key]=cov(w)
  tt=terms+(['oceanic'] if scope.startswith('all') else [])+(['unknown_origin'] if scope=='all_including_unknown' else [])
  w=w.copy();w['oceanic']=w.origin.eq('oceanic').astype(float);w['unknown_origin']=w.origin.eq('unknown').astype(float)
  focus=['fd','fragment','climate_heterogeneity','outer_gap','nearest_island','assurance','fd_assurance','frag_assurance','oceanic']
  fit(key+'/geo',w,ys,tt,focus)
  if 'fragment' in tt:
   reduced=[x for x in tt if x not in ['outer_gap','nearest_island','area']]
   fit(key+'/reduced',w,ys,reduced,focus)
  for k in ['original_auto5','candidate_auto5','combined_bag_cross5','expanded_bag_cross5','raz_bag_cross5','raz_fruit5','raz_seed5']:
   h=w.dropna(subset=ys+tt+[k]).copy();h['assurance']=h[k];h['fd_assurance']=(h.fd-h.fd.mean())*(h.assurance-h.assurance.mean())
   fit(key+'/'+k+'/same_base',h,ys,tt,focus)
   fit(key+'/'+k+'/assurance',h,ys,tt+['assurance','fd_assurance'],focus)
   if tag.startswith('fixed_climate'):
    h['frag_assurance']=(h.fragment-h.fragment.mean())*(h.assurance-h.assurance.mean())
    fit(key+'/'+k+'/dual',h,ys,tt+['assurance','fd_assurance','frag_assurance'],focus)
    if k in ['expanded_bag_cross5','original_auto5'] and scope=='oceanic':
     for b in sorted(h.block.unique()):fit(key+'/'+k+'/leaveout/'+str(b),h[h.block.ne(b)],ys,tt+['assurance','fd_assurance','frag_assurance'],focus)
  # Same exact carrier comparison, different assurance estimands.
  h=w.dropna(subset=ys+tt+['original_auto5','combined_bag_cross5','expanded_bag_cross5','raz_bag_cross5']).copy()
  for k in ['original_auto5','combined_bag_cross5','expanded_bag_cross5','raz_bag_cross5']:
   h['assurance']=h[k];h['fd_assurance']=(h.fd-h.fd.mean())*(h.assurance-h.assurance.mean())
   fit(key+'/common/'+k,h,ys,tt+['assurance','fd_assurance'],focus)
geom=['log_n','fd','pool_log_visitors','log_cells','area','fragment','climate_heterogeneity','outer_gap','nearest_island']
for y in ['climate_res','climate_relative']:
 models(base,'fixed_climate/'+y,['log_strict',y],geom)
# For each measured profile sample require every congener used in the count to be
# used in all pairwise divergence endpoints. Profile-only samples are distinct
# from same carrier climate-complete samples.
for m in [1,2,3]:
 pr=g.profile(core,m);sr=g.profile(src,m)
 for mode,p in [('named',g.mix(pr)),('expanded',g.mix(pr+sr)),('survey',g.mix(sr))]:
  for climate in [False,True]:
   rr=[];support0=collections.Counter()
   eligible=a[pd.MultiIndex.from_frame(a[['island_id','species']]).isin(set(p)&set(cv) if climate else set(p))]
   for (i,gen),w in eligible.groupby(['island_id','genus']):
    if len(w)<2:continue
    key=(i,gen)
    if i not in geo.index or key not in cx.index or key not in gdf.index:continue
    ix=cx.loc[key];gg=geo.loc[i]
    if not ix.standard or not isinstance(gg.archipelago,str) or not gg.archipelago.strip():continue
    ss=[s for s in w.species if (i,s) in p and (not climate or (i,s) in cv)]
    if len(ss)<2:continue
    n0=len(ss);z=w.set_index('species').loc[ss];pair=list(itertools.combinations(ss,2))
    rr0=dict(island_id=i,genus=gen,block=gg.archipelago,origin=origin_type(gg.origin_manual),measured_n=n0,strict_n=int(z.strict.sum()),endemic_n=int(z.endemic.sum()),roster_n=int(counts.loc[key,'roster_n']),coverage=n0/counts.loc[key,'roster_n'],log_n=np.log1p(n0),log_strict=np.log1p(z.strict.sum()),log_endemic=np.log1p(z.endemic.sum()),guild=np.mean([g.js(p[i,s][1],p[i,t][1]) for s,t in pair]),log_degree=np.mean([np.log1p(min(p[i,s][0],p[i,t][0])) for s,t in pair]),fd=ix.fd,pool_log_visitors=ix.pool_log_visitors)
    for k in ['area','fragment','climate_heterogeneity','outer_gap','nearest_island','relief']:rr0[k]=gdf.loc[key,k]
    for k,x in context.items():rr0[k]=x.get(key,np.nan)
    if climate:
     rr0['climate_res']=np.mean([np.log1p(np.sum((cv[i,s]-cv[i,t])**2)) for s,t in pair]);rr0['log_cells']=np.mean([np.log1p(min(cells[i,s],cells[i,t])) for s,t in pair])
    rr.append(rr0)
   w=pd.DataFrame(rr)
   if not len(w):continue
   tag=f'direct/m{m}/{mode}/'+('climate_common' if climate else 'visitation_only')
   w['panel']=tag;car.append(w)
   ys=['log_strict','guild']+(['climate_res'] if climate else [])
   tt=['log_n','fd','pool_log_visitors','log_degree','area','fragment','climate_heterogeneity','outer_gap','nearest_island']+(['log_cells'] if climate else [])
   models(w,tag,ys,tt)
   print(tag,cov(w),cov(w[w.origin.eq('oceanic')]),flush=True)
# Same-study identity and guild divergence are distinct; source-local morpholabels
# never compared across studies. Equal survey weight rather than pooled study richness.
rows=[];src=src[src.guild.ne('unresolved')].copy()
for (i,source,survey,gen),w in src.groupby(['island_id','source','survey','genus']):
 if i not in geo.index or (i,gen) not in cx.index or not cx.loc[i,gen].standard:continue
 gg=geo.loc[i];ix=cx.loc[i,gen];key=(i,gen)
 if not isinstance(gg.archipelago,str) or not gg.archipelago.strip() or key not in gdf.index:continue
 prof={s:t[['label','guild']].drop_duplicates().set_index('label').guild.to_dict() for s,t in w.groupby('species') if (i,s) in status.index}
 for s,t in itertools.combinations(sorted(prof),2):
  x,y=prof[s],prof[t];degree=min(len(x),len(y))
  if degree<1:continue
  c0=dict(island_id=i,genus=gen,block=gg.archipelago,origin=origin_type(gg.origin_manual),source=source,survey=survey,sa=s,sb=t,degree=degree,log_degree=np.log1p(degree),guild=v.js(x,y),identity=1-len(set(x)&set(y))/len(set(x)|set(y)),fd=ix.fd,pool_log_visitors=ix.pool_log_visitors,strict_pair=bool(status.loc[i,s].strict and status.loc[i,t].strict),disjoint_strict=False)
  if (i,s) in cv and (i,t) in cv:c0['climate_res']=np.log1p(np.sum((cv[i,s]-cv[i,t])**2));c0['log_cells']=np.log1p(min(cells[i,s],cells[i,t]))
  rows.append(c0)
w=pd.DataFrame(rows)
for col in ['climate_res','log_cells']:
 if col not in w:w[col]=np.nan
w.to_csv(O/'same_survey_pairs.csv.gz',index=False)
# Aggregate first across exact pair's repeated studies, then genus-island.
for m in [1,2,3]:
 for climate in [False,True]:
  q=w[w.degree.ge(m)].copy();ys=['guild','identity']+(['climate_res'] if climate else [])
  tt=['fd','pool_log_visitors','log_degree']+(['log_cells'] if climate else [])
  q=q.dropna(subset=ys+tt).groupby(['island_id','genus','block','origin','sa','sb'])[ys+tt].mean().reset_index()
  for origin in ['all','oceanic','continental','all_including_unknown']:
   z=q[q.origin.ne('unknown')] if origin=='all' else q if origin=='all_including_unknown' else q[q.origin.eq(origin)]
   tag=f'same_survey/m{m}/'+('climate_common' if climate else 'visitation_only')+'/'+origin
   a0,b0=v.fit_multi(z,ys,tt,['fd','log_degree']);results[tag]=a0
   support[tag]=dict(pairs=len(z),units=len(z[['island_id','genus']].drop_duplicates()),islands=z.island_id.nunique(),blocks=z.block.nunique())
   if b0 is not None:mom[tag]=b0
pd.concat(car,ignore_index=True).to_csv(O/'direct_lineages.csv.gz',index=False)
base.to_csv(O/'fixed_climate_assurance.csv.gz',index=False)
receipt=dict(coverage=coverage,support=support,results=results,moments=mom,climate_counts={k:cl[k] for k in ['native_union','native_500','native_islands']},trait_species={k:len(tr[k]) for k in ['original_auto','candidate_auto','combined_bag_cross','expanded_bag_cross','raz_bag_cross']},named_edges=len(l),survey_local_edges=len(src))
(O/'results.json.gz').write_bytes(gzip.compress(json.dumps(receipt,allow_nan=False,separators=(',',':')).encode(),mtime=0))
print('fit',len(mom),'attempts',len(results),'same survey pair rows',len(w),flush=True)
