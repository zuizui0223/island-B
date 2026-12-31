"""Exact native roster, same-island/source positive records; leave-focal-genus backgrounds."""
import argparse, pathlib,sys,json,zipfile,hashlib
from functools import lru_cache
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v180'))
from calibrate import ident,prep,alpha
from portfolio_metrics import metrics,expected,selftest
NAME=['same_guild_backup','worst_guild_retention','half_identity_guild_retention']
def run(p,out):
 selftest()
 # identical eligible species/native filters as v184
 with zipfile.ZipFile(p/'master.zip') as z:
  el=pd.read_csv(z.open(next(k for k in z.namelist() if k.endswith('/acquisition_status_by_species.csv.gz'))),compression='gzip',usecols=['angiosperm_analysis_eligible','accepted_species'])
 elig=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
 n=pd.read_csv(p/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
 n=n[n.origin_status.eq('native')&n.species.isin(elig)&n.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',na=False)].copy()
 n['genus']=n.species.str.split().str[0];n=n.drop_duplicates()
 assert n.species.nunique()==51881 and n.island_id.nunique()==425
 names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda z:ident('plant',z))
 def match(f):
  q=pd.read_csv(p/'v183_network'/f,keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one')
  return q[q.plant_genus.eq(q.genus)].drop(columns='plant_genus')
 glob=match('global.csv.gz');loc=match('local.csv.gz').merge(n[['island_id','species','genus']].drop_duplicates(),on=['island_id','species','genus'],validate='many_to_one')
 gm=pd.concat([glob[['visitor_key','guild']],loc[['visitor_key','guild']]]).drop_duplicates();gm=gm[~gm.guild.isin(['unresolved',''])];gm=gm[~gm.visitor_key.duplicated(keep=False)]
 reg=gm.set_index('visitor_key').guild.to_dict();loc=prep(loc,reg)
 guilds=sorted(set(reg.values()));gmap={v:i for i,v in enumerate(guilds)}
 vi={v:i for i,v in enumerate(reg)};vg=np.array([gmap[reg[v]] for v in vi],dtype=np.int8)
 loc=loc[['island_id','study','species','genus','visitor_key','guild','relation']].drop_duplicates()
 print('native records',len(loc),loc.island_id.nunique(),flush=True)
 # geometry fixed to earlier roster; retain same raster quality coverage
 geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
 rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])]
 from scipy.spatial import cKDTree
 geo['block']=(np.floor((geo.island_latitude+90)/15).astype(int).astype(str)+':'+np.floor((geo.island_longitude+180)/15).astype(int).astype(str));geo['nearest_island']=np.log1p(2*6371*np.arcsin(np.clip(cKDTree(xyz).query(xyz,k=2)[0][:,1]/2,0,1)))
 geo['area']=np.log(geo.area_km2);geo['outer_gap']=np.log1p(geo.distance_to_continent_km);geo['abs_lat']=abs(geo.island_latitude)
 dem=pd.read_csv(p/'island_raster_metrics_v1461.csv.gz',dtype={'island_id':str})
 dem['relief']=np.log1p((dem.elev_p90-dem.elev_p10).clip(lower=0)).where(dem.dem_polygon_fraction.ge(.6));dem['fragment']=dem.frag250.where(dem.dem_polygon_fraction.ge(.6))
 v=['bio1','bio4','bio12','bio15'];sc=dem[[x+'_mean' for x in v]].std().to_numpy();va=dem[[x+'_var' for x in v]].to_numpy()/sc**2
 dem['climate_heterogeneity']=pd.Series(np.log1p(va.sum(axis=1)),index=dem.index).where(dem.climate_polygon_fraction.ge(.6))
 geo=geo.merge(dem[['island_id','relief','fragment','climate_heterogeneity']],on='island_id',how='left',validate='one_to_one')
 # Macro context must be measured outside the focal genus, not inferred from its species.
 fixed=pd.read_csv(p/'v182_af_coded_pairs.csv.gz'); assert len(fixed)==5424
 Z=linkage(pdist(xyz),method='complete')
 regions={dist:geo.set_index('island_id').assign(region=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')).region.map(lambda x:f'{dist}:{x}') for dist in [250,500]}
 native=n[['island_id']].drop_duplicates()
 rsets={dist:native.assign(region=native.island_id.map(regn)).groupby('region').island_id.agg(list).to_dict() for dist,regn in regions.items()}
 want={}
 for dist in [250,500]:
  for ri,q in fixed[fixed.protocol.eq('range'+str(dist))].groupby('region'):
   for i in rsets[dist][ri]:want.setdefault(i,set()).update(q.genus)
 rows=[];ctx=[]
 for scope,src in [('visitation',loc),('explicit_pollination',loc[loc.relation.eq('pollination')])]:
  # Avoid singleton study groups with no independent background.
  src=src[src.groupby(['island_id','study']).species.transform('nunique').ge(4)]
  for (i,s),q in src.groupby(['island_id','study'],sort=False):
   q=q.drop(columns='relation').drop_duplicates()
   cc=q[q.guild.ne('unresolved')].copy();cc['vid']=cc.visitor_key.map(vi).astype(int)
   if len(cc)<10:continue
   sizes=q.groupby('species').size();genera=q[['species','genus']].drop_duplicates().set_index('species').genus.to_dict()
   P={}
   for sp,z in cc.groupby('species'):
    a=np.sort(z.vid.unique());k=len(a);cov=k/sizes[sp]
    if cov<.5:continue
    c=np.bincount(vg[a],minlength=len(guilds));P[sp]=(c,cov,genera[sp],a)
   if not P:continue
   stats=q.groupby('genus').agg(links=('species','size'),plants=('species','nunique'));stats['classified']=cc.groupby('genus').size();stats=stats.fillna(0)
   gt={g:v.to_numpy(float) for g,v in stats.iterrows()};t=np.array([len(q),q.species.nunique(),len(cc)],float)
   vc=cc[['genus','vid']].drop_duplicates();allids=vc.vid.unique();total=np.bincount(vg[allids],minlength=len(guilds))
   exclusive=vc[~vc.vid.duplicated(keep=False)];exc={g:np.bincount(vg[z.vid.unique()],minlength=len(guilds)) for g,z in exclusive.groupby('genus')}
   zero=np.zeros(len(guilds),int)
   @lru_cache(None)
   def bg(g):
    nl,np_,nc=t-gt.get(g,np.zeros(3));c=total-exc.get(g,zero);nv=c.sum()
    if nl<10 or np_<3 or nv<5 or nc/nl<.5:return None
    return c,np.log1p(nv),np.log1p(np_),np.log1p(nl),nc/nl
   for sp,(c,cov,g,a) in P.items():
    b=bg(g)
    if b is None:continue
    pool,lv,lp,ll,bc=b;k=int(c.sum());m=metrics(c);null=np.array(expected(tuple(pool),k))
    r=dict(scope=scope,island_id=i,study=s,species=sp,genus=g,degree=k,log_degree=np.log1p(k),focal_classified=cov,background_FD=alpha(pool.astype(float)),bg_visitors=lv,bg_plants=lp,bg_links=ll,bg_classified=bc,focal_FD=alpha(c.astype(float)) if k>=2 else np.nan)
    for j,key in enumerate(NAME):r[key]=m[j];r['expected_'+key]=null[j];r['excess_'+key]=m[j]-null[j]
    rows.append(r)
   if scope!='visitation' or i not in want:continue
   # Macro background is independently observed nonfocal plant portfolios, not
   # projected visitors of focal species. Exclude focal genus at both levels.
   for g in set(want[i])&set(gt)|({'__absent__'} if set(want[i])-set(gt) else set()):
    b=bg(g)
    if b is None:continue
    pp=[(v[0],v[1]) for v in P.values() if v[2]!=g]
    if len(pp)<3:continue
    m=np.array([metrics(c) for c,_ in pp]).mean(axis=0)
    pool,lv,lp,ll,bc=b
    rr=dict(island_id=i,study=s,background_FD=alpha(pool.astype(float)),bg_visitors=lv,bg_plants=lp,bg_classified=bc,mean_degree=float(np.mean([np.log1p(c.sum()) for c,_ in pp])),mean_focal_classified=float(np.mean([co for _,co in pp])),nprofiles=len(pp),**dict(zip(NAME,m)))
    for h in ([g] if g!='__absent__' else set(want[i])-set(gt)):ctx.append({**rr,'genus':h})
  print(scope,'profiles cumulative',len(rows),'context',len(ctx),flush=True)
 d=pd.DataFrame(rows).merge(geo[['island_id','block','area','outer_gap','nearest_island','abs_lat','relief','fragment','climate_heterogeneity']],on='island_id',how='left',validate='many_to_one')
 assert d.block.notna().all()
 # Store only derived rows in private checkpoint, not raw interaction IDs.
 d.to_csv(p/'v185_portfolios.csv.gz',index=False)
 C=pd.DataFrame(ctx);cols=['background_FD','bg_visitors','bg_plants','bg_classified','mean_degree','mean_focal_classified','nprofiles']+NAME
 C=C.groupby(['island_id','genus'])[cols].mean().reset_index()
 cc=[]
 for dist in [250,500]:
  z=C.assign(region=C.island_id.map(regions[dist])).dropna(subset=['region'])
  a=z.groupby(['region','genus']).agg(**{k:(k,'mean') for k in cols},covered_islands=('island_id','nunique')).reset_index()
  a['protocol']='range'+str(dist); a['total_islands']=a.region.map(lambda r:len(rsets[dist].get(r,[])));a['coverage']=a.covered_islands/a.total_islands
  cc.append(a)
 ctx=pd.concat(cc);ctx=ctx[ctx.total_islands.gt(0)].copy();assert ctx.coverage.between(0,1).all()
 ctx.to_csv(p/'v185_region_context.csv.gz',index=False)
 rec={'fixed_rows':len(fixed),'native_species':n.species.nunique(),'native_islands':n.island_id.nunique(),'native_dedup_claims':len(loc),'guilds':guilds,'source_sha256':hashlib.sha256((p/'v183_network/local.csv.gz').read_bytes()).hexdigest(),'portfolio_support':{},'region_support':{}}
 for scope,dd in d.groupby('scope'):
  for key,w in [('all',dd),('degree2',dd[dd.degree.ge(2)]),('degree2_null',dd[dd.degree.ge(2)&dd.expected_same_guild_backup.notna()]),('degree3_null',dd[dd.degree.ge(3)&dd.expected_same_guild_backup.notna()])]:
   rec['portfolio_support'][scope+'/'+key]={'rows':len(w),'plants':w.species.nunique(),'networks':len(w[['island_id','study']].drop_duplicates()),'islands':w.island_id.nunique(),'blocks':w.block.nunique(),'studies':w.study.nunique()}
 for dist in [250,500]:
  z=fixed[fixed.protocol.eq('range'+str(dist))].merge(ctx,on=['protocol','region','genus'],how='inner',validate='many_to_one')
  for key,w in [('one',z),('two',z[z.covered_islands.ge(2)])]:
   inf=w[w.feasible_width.gt(0)];rec['region_support'][str(dist)+'/'+key]={'rows':len(w),'informative_rows':len(inf),'pairs':inf.pair_key.nunique(),'regions':inf.region.nunique(),'blocks':inf.block.nunique(),'genera':inf.genus.nunique(),'disjoint':int(inf.disjoint.sum())}
 (out/'support.json').write_text(json.dumps(rec,indent=2,default=lambda x:x.item(),allow_nan=False));print(json.dumps(rec,indent=2,default=lambda x:x.item()),flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);v=a.parse_args();run(v.private,v.out)
