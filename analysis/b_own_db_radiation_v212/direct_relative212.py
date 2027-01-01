"""Rebuild exact direct-visit/climate-complete carrier, standardize climate
distance by available raster variance, and leave out each archipelago.
Do not use species co-occurrence as visitation or compare raw morpholabels
across networks. The same plant incidence pairs underlie all three outcomes."""
import pathlib,sys,zipfile,json,gzip,itertools
import pandas as pd,numpy as np
H=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v211'));sys.path.insert(0,str(H.parent/'b_own_db_radiation_v209'))
from integrate211 import expanded,P
import geography209 as g
v=g.v;O=P/'v212_owner'
n,l,reg=expanded();l=pd.concat([l,pd.read_csv(O/'extra_named_edges.csv.gz')],ignore_index=True).drop_duplicates(['island_id','plant_key','visitor_key'])
r=l[['visitor_key','guild']].drop_duplicates();r=r[r.guild.ne('unresolved')&~r.visitor_key.duplicated(keep=False)];reg={**reg,**r.set_index('visitor_key').guild.to_dict()}
core=l.assign(label=l.visitor_key,guild=l.visitor_key.map(reg).fillna('unresolved'),source='Named',survey='Named')
s=pd.concat([pd.read_csv(P/'v209_owner/survey_local_edges.csv.gz'),pd.read_csv(P/'v211_owner/field_survey_local.csv.gz'),pd.read_csv(O/'extra_survey_edges.csv.gz')],ignore_index=True)
c,env,_=v.climate(n);cv=c.set_index(['island_id','species'])[[e+'_res' for e in env]].apply(lambda z:z.to_numpy(float),axis=1).to_dict()
status=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
a=status[status.origin_status.eq('native')&status.endemic_status.isin(['endemic','nonendemic'])][['island_id','species']].drop_duplicates();a['genus']=a.species.str.split().str[0]
ras=pd.read_csv(P/'island_raster_metrics_v1461.csv.gz').set_index('island_id')
with zipfile.ZipFile(P/'v157_centroid_sealed.zip') as z:
 q=next(x for x in json.loads(z.read('centroid_receipt.json'))['panels'] if x['name']=='climate' and x['unc']==500)
V=sum(ras[e.replace('clim','bio')+'_var']/q['sd'][e]**2 for e in q['env'])
data=pd.read_csv(O/'direct_lineages.csv.gz');res={};mom={};sup={}
def fit(tag,w,ys,tt):
 z=w.dropna(subset=ys+tt);r,b=v.fit_multi(z,ys,tt,['fd','fragment','climate_heterogeneity']);res[tag]=r;sup[tag]=dict(units=len(z),islands=z.island_id.nunique(),blocks=z.block.nunique(),strict_incidence=int(z.strict_n.sum()),measured_incidence=int(z.measured_n.sum()))
 if b is not None:mom[tag]=b
for m in [1,2,3]:
 p=g.mix(g.profile(core,m)+g.profile(s,m))
 z=a[pd.MultiIndex.from_frame(a[['island_id','species']]).isin(set(p)&set(cv))]
 rows=[]
 for (i,gen),x in z.groupby(['island_id','genus']):
  if len(x)<2:continue
  ss=sorted(x.species);d=[np.sum((cv[i,s]-cv[i,t])**2) for s,t in itertools.combinations(ss,2)]
  width=V.get(i,np.nan)
  rows.append((i,gen,len(ss),np.mean(np.log1p(d)),np.mean(np.log1p(np.asarray(d)/width)) if width>1e-10 else np.nan))
 k=pd.DataFrame(rows,columns=['island_id','genus','ncheck','raw_check','climate_relative'])
 q=data[data.panel.eq(f'direct/m{m}/expanded/climate_common')].merge(k,on=['island_id','genus'],how='left',validate='one_to_one')
 assert q.measured_n.eq(q.ncheck).all() and np.allclose(q.climate_res,q.raw_check)
 for o in ['all','all_including_unknown','oceanic','continental']:
  w=q[q.origin.ne('unknown')].copy() if o=='all' else q.copy() if o=='all_including_unknown' else q[q.origin.eq(o)].copy()
  w['oceanic']=w.origin.eq('oceanic').astype(float);w['unknown_origin']=w.origin.eq('unknown').astype(float)
  tt=['log_n','fd','pool_log_visitors','log_degree','log_cells','area','fragment','climate_heterogeneity','outer_gap','nearest_island']+(['oceanic'] if o.startswith('all') else [])+(['unknown_origin'] if o=='all_including_unknown' else [])
  w=w.dropna(subset=['climate_relative'])
  for cy in ['climate_res','climate_relative']:
   yy=['log_strict','guild',cy];tag=f'm{m}/{o}/{cy}';fit(tag+'/fit',w,yy,tt)
   if m==2 and o=='all':
    for block in sorted(w.block.unique()):fit(tag+'/leaveout/'+str(block),w[w.block.ne(block)],yy,tt)
(O/'direct_relative_results.json.gz').write_bytes(gzip.compress(json.dumps(dict(results=res,moments=mom,support=sup),allow_nan=False,separators=(',',':')).encode(),mtime=0))
print('relative direct fits',len(mom),flush=True)
