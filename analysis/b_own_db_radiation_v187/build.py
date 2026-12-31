"""Whole native flora, nonfocal-genus documented portfolios, matched macro response sets.
Projected global records describe plant-species portfolios, not actual local visitors.
"""
import argparse,pathlib,sys,zipfile,json,hashlib,collections
from types import SimpleNamespace
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist
from scipy.linalg import helmert,solve_triangular
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v176'))
from carrier import assurance,ident,prep,readmaster,floral
from restore_pairs import labels,load_centroids,source_traits,load_tree,TREE_PIN
from nhm_traits import cat,COLOR,FORM,SYM
import restore_pairs
K=['island_id','genus']
def disrate(D,Y,hl=None):
 n=len(D);H=helmert(n,full=False);a=np.log(2)/hl if hl else 0
 C=H@(-D/2 if not a else np.expm1(-a*D)/(2*a))@H.T
 try:L=np.linalg.cholesky((C+C.T)/2)
 except np.linalg.LinAlgError:return np.nan
 W=solve_triangular(L,H@Y,lower=True,check_finite=False)
 return float(np.sum(W**2)/(W.shape[0]*W.shape[1]))
def context(n,pp,scope):
 # Average plant portfolios over nonfocal genera, then equal-genus weighting.
 # Coverage denominator = all other species with exact native records.
 d=n.merge(pp,on=['species'] if scope=='projected' else ['island_id','species'],how='inner',validate='many_to_one')
 cols=['backup','retention','portfolio_FD','log_degree','log_studies','classified']
 a=d.groupby(K)[cols].mean();a['nprofiles']=d.groupby(K).size();a['one']=1
 cnt=n.groupby(K).size().rename('total')
 x=pd.concat([a,cnt],axis=1).fillna(0)
 b=x.groupby(level=0).transform('sum')-x
 good=(b.nprofiles>=10)&(b.one>=5)&(b.total>0)
 out=b[good].copy()
 for col in cols:out[col]/=out.one
 out['coverage']=out.nprofiles/out.total;out['nprofiles']=np.log1p(out.nprofiles)
 out['ngenera']=np.log1p(out.one)
 return out[cols+['coverage','nprofiles','ngenera']].add_prefix(scope+'_').reset_index()
def main(p,o):
 with zipfile.ZipFile(p/'master.zip') as z:
  e=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/acquisition_status_by_species.csv.gz'))),compression='gzip',usecols=['accepted_species','angiosperm_analysis_eligible'])
 elig=set(e.loc[e.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
 s,known,_=labels(p/'chapter1_status_flora.csv.gz',elig);n=s[s.origin_status.eq('native')][['island_id','species','genus']].drop_duplicates()
 assert (n.species.nunique(),n.island_id.nunique())==(51881,425)
 names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda x:x.species.map(lambda v:ident('plant',v)))
 def load(file):
  d=pd.read_csv(p/'v183_network'/file,keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one');return d[d.plant_genus.eq(d.genus)]
 g=load('global.csv.gz');l=load('local.csv.gz').merge(n,on=['island_id','species','genus'],validate='many_to_one')
 reg=pd.concat([g[['visitor_key','guild']],l[['visitor_key','guild']]]).drop_duplicates();reg=reg[~reg.guild.isin(['unresolved',''])];reg=reg[~reg.visitor_key.duplicated(keep=False)].set_index('visitor_key').guild.to_dict()
 def portfolio(z,keys):
  d=prep(z,reg);a=d.groupby(keys).agg(studies=('study','nunique'),total=('visitor_key','nunique'))
  q=d[d.guild.ne('unresolved')][keys+['visitor_key','guild']].drop_duplicates()
  c=q.groupby(keys+['guild']).size().unstack(fill_value=0);k=c.sum(axis=1)
  a=a.join(pd.DataFrame({'degree':k,'backup':1-c.eq(1).sum(axis=1)/k,'retention':1-c.max(axis=1)/k,'portfolio_FD':1-(c*(c-1)).sum(axis=1)/(k*(k-1))}))
  a['classified']=a.degree/a.total
  a=a[a.degree.ge(2)&a.classified.ge(.5)].copy();a['log_degree']=np.log1p(a.degree);a['log_studies']=np.log1p(a.studies)
  return a.reset_index()
 gp=portfolio(g,['species']);lp=portfolio(l,['island_id','species'])
 gg=prep(g,reg);gg=gg[gg.guild.ne('unresolved')][['species','visitor_key','guild']].drop_duplicates();G=gg.groupby('species').guild.agg(lambda x:tuple(sorted(set(x)))).to_dict();G={sp:G[sp] for sp in gp.species}
 print('native',len(n),'documented global plants',len(gp),'local profiles',len(lp),flush=True)
 C=context(n,gp,'projected').merge(context(n,lp,'local'),on=K,how='left',validate='one_to_one')
 # Quantitative AF source rank, not actual local measurements. Independent nonfocal genera.
 a,_=assurance(p,n);v=n.merge(a[['assurance_rank']],left_on='species',right_index=True,how='inner').dropna(subset=['assurance_rank'])
 q=v.groupby(K).assurance_rank.agg(['mean','size']);q['one']=1.
 q=q.reindex(n.groupby(K).size().index,fill_value=0);b=q.groupby(level=0).transform('sum')-q
 af=(b['mean']/b.one).where((b['size']>=5)&(b.one>=3))
 A=pd.DataFrame({'assurance':af,'assurance_n':np.log1p(b['size']),'assurance_genera':np.log1p(b.one)}).reset_index()
 C=C.merge(A,on=K,how='left',validate='one_to_one')
 # Direct local-only alternative retained (no imputed local profiles).
 CL=context(n,lp,'local').merge(A,on=K,how='left',validate='one_to_one')
 geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
 rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])]
 geo['block']=(np.floor((geo.island_latitude+90)/15).astype(int).astype(str)+':'+np.floor((geo.island_longitude+180)/15).astype(int).astype(str))
 geo['nearest_island']=np.log1p(2*6371*np.arcsin(np.clip(cKDTree(xyz).query(xyz,k=2)[0][:,1]/2,0,1)))
 geo['area']=np.log(geo.area_km2);geo['outer_gap']=np.log1p(geo.distance_to_continent_km);geo['abs_lat']=abs(geo.island_latitude)
 raster=pd.read_csv(p/'island_raster_metrics_v1461.csv.gz',dtype={'island_id':str})
 raster['relief']=np.log1p((raster.elev_p90-raster.elev_p10).clip(lower=0)).where(raster.dem_polygon_fraction.ge(.6));raster['fragment']=raster.frag250.where(raster.dem_polygon_fraction.ge(.6))
 geo=geo.merge(raster[['island_id','relief','fragment']],on='island_id',how='left',validate='one_to_one')
 eff=pd.read_csv(p/'effort.csv',usecols=['island_id','n_records']);eff['effort']=np.log1p(eff.n_records);geo=geo.merge(eff[['island_id','effort']],on='island_id',how='left',validate='one_to_one')
 args=SimpleNamespace(key=p/'key.pem',sealed_zip=p/'v157_centroid_sealed.zip',recovery_zip=p/'v157_centroid_recovery.zip')
 panels,_,_=load_centroids(args,known);ce,m=panels[500];ce=ce[ce.n_cells.ge(3)].copy()
 env=m['env'];rv=raster[[x.replace('clim','bio')+'_var' for x in env]].to_numpy()/np.array([m['sd'][x] for x in env])**2
 raster['climate_heterogeneity']=pd.Series(np.log1p(rv.sum(axis=1)),index=raster.index).where(raster.climate_polygon_fraction.ge(.6))
 geo=geo.merge(raster[['island_id','climate_heterogeneity']],on='island_id',how='left',validate='one_to_one')
 geocol=['island_id','block','area','outer_gap','nearest_island','abs_lat','relief','fragment','climate_heterogeneity','effort']
 # Complete endemism known roster for full macro count, including zero endemic genera.
 full=known.groupby(K).agg(n_species=('species','size'),endemic_n=('is_endemic','sum')).reset_index()
 count=n.groupby(K).size().rename('native_n').reset_index()
 full=full.merge(count,on=K,validate='one_to_one');full['coverage']=full.n_species/full.native_n
 full['panel']='full';full['climate']=np.nan
 # Climate disparity and floral disparity computed only on identical measured taxa.
 N,aud=source_traits(p/'master.zip');print('climate rows',len(ce),'trait species',len(N),flush=True)
 ce=ce.merge(N[['flower_primary_color','floral_form','floral_symmetry']],left_on='species',right_index=True,how='left',validate='many_to_one')
 def mk(z,tag,field=None):
  rows=[]
  for (i,g),w in z.groupby(K,sort=False):
   if len(w)<3:continue
   Y=w[env].to_numpy(float);V=w.V.iloc[0]
   if not np.isfinite(Y).all() or V<=0:continue
   # squared pairwise centroid separation relative to available climate variance
   climate=float(np.mean(pdist(Y,'sqeuclidean'))/(2*V))
   r=dict(island_id=i,genus=g,panel=tag,n_species=len(w),endemic_n=int(w.is_endemic.sum()),climate=climate,mean_cells=np.log(w.n_cells).mean())
   if field:
    a=w[field].tolist();r['floral']=float(np.mean([1-len(set(a[j])&set(a[k]))/len(set(a[j])|set(a[k])) for j in range(len(a)) for k in range(j)]))
   rows.append(r)
  return pd.DataFrame(rows)
 subsets=[mk(ce,'climate')]
 # Expanded flower descriptions: original species-direct/legacy flora first,
 # NHM OCR exact binomial nonconflicting source descriptions fill only missing.
 na,e=readmaster(p);F,_=floral(p,e,na);native=set(na.species)
 nhm=p/'v176_sources/nhm'
 assert (nhm/'source_commit.txt').read_text().strip()=='4843c22bb2fc91018d9828dcddebf067c83b1097'
 for line in (nhm/'sha256.txt').read_text().splitlines():
  h,fn=line.split('  ',1)
  if fn.endswith('sha256.txt'):continue
  assert hashlib.sha256((nhm/pathlib.Path(fn).relative_to('floral-original')).read_bytes()).hexdigest()==h
 ns=[]
 for file in sorted((nhm/'ocr-traits').glob('*.csv')):
  if file.name.startswith('combined'):continue
  d0=pd.read_csv(file,low_memory=False);d0=d0[d0.taxon.isin(native)&d0.wfo.notna()&d0.source.notna()].copy()
  d0['color']=[next((x for x in [cat(c,COLOR),cat(f,COLOR),cat(p,COLOR)] if x is not None),None) for c,f,p in zip(d0['corolla colour'],d0['flower colour'],d0['petal colour'])]
  d0['form']=d0['flower shape'].map(lambda x:cat(x,FORM));d0['symmetry']=d0['flower symmetry'].map(lambda x:cat(x,SYM))
  ns.append(d0[['taxon','source','color','form','symmetry']])
 ext=pd.concat(ns)
 for k in ['color','form','symmetry']:
  tmp=ext[['taxon','source',k]].dropna().drop_duplicates().groupby(['taxon','source'])[k].agg(lambda x:x.iloc[0] if len(set(x))==1 else None).dropna()
  tmp=tmp.groupby(level=0).agg(lambda x:x.iloc[0] if len(set(x))==1 else None).dropna()
  field=k+'_augmented';ce[field]=ce.species.map({**tmp.to_dict(),**F[k]})
  subsets.append(mk(ce.dropna(subset=[field]),field,field))
 ce['documented_guild_set']=ce.species.map(G)
 subsets.append(mk(ce.dropna(subset=['documented_guild_set']),'documented_guild_set','documented_guild_set'))

 for field in ['flower_primary_color','floral_form','floral_symmetry']:
  subsets.append(mk(ce.dropna(subset=[field]),field,field))
 # Dated phylogeny: restrict all parallel outcomes to same exact tree tips.
 restore_pairs.PIN= TREE_PIN
 tree,_=load_tree(p/'v160_carruthers_tree.zip');zz=ce[ce.species.isin(tree.byname)]
 rate=[]
 for (i,g),w in zz.groupby(K,sort=False):
  if len(w)<3:continue
  Y=w[env].to_numpy(float);V=w.V.iloc[0]
  if not np.isfinite(Y).all() or V<=0:continue
  ids=[tree.byname[x] for x in w.species];D,age,L,_=tree.matrix(ids)
  if age<=.01 or L<=0 or np.min(D[np.triu_indices(len(ids),1)])<.01:continue
  bm=disrate(D,Y);ou=disrate(D,Y,10)
  if not np.isfinite(bm+ou):continue
  rate.append(dict(island_id=i,genus=g,panel='dated',n_species=len(w),endemic_n=int(w.is_endemic.sum()),climate=float(np.mean(pdist(Y,'sqeuclidean'))/(2*V)),mean_cells=np.log(w.n_cells).mean(),split_density=np.log((len(w)-1)/L),crown_age=np.log(age),BM=np.log1p(bm/.01),OU=np.log1p(ou/.01)))
 subsets.append(pd.DataFrame(rate))
 d=pd.concat([full]+[x.merge(full[K+['native_n']],on=K,validate='one_to_one').assign(coverage=lambda x:x.n_species/x.native_n) for x in subsets],ignore_index=True)
 d=d.merge(geo[geocol],on='island_id',how='left',validate='many_to_one')
 d=d.merge(C.drop(columns=[x for x in C if x.startswith('local_')]),on=K,how='left',validate='many_to_one')
 d=d.merge(CL[K+[x for x in CL if x.startswith('local_')]],on=K,how='left',validate='many_to_one')
 # Assurance may exist even if projected support does not; restore from full context table.
 d=d.drop(columns=['assurance','assurance_n','assurance_genera']).merge(A,on=K,how='left',validate='many_to_one')
 d.to_csv(p/'v187_macro.csv.gz',index=False)
 rec={'native_species':n.species.nunique(),'native_islands':n.island_id.nunique(),'native_rows':len(n),'known_endemism_rows':len(known),'global_documented_multi_partner_species':len(gp),'local_documented_multi_partner_plant_islands':len(lp),'global_context_units':len(C),'global_context_islands':C.island_id.nunique(),'local_context_units':len(CL),'local_context_islands':CL.island_id.nunique(),'panels':{}}
 for k,w in d.groupby('panel'):
  rec['panels'][k]={}
  for label,x in [('all',w),('projected',w.dropna(subset=['projected_retention'])),('projected_assurance',w.dropna(subset=['projected_retention','assurance'])),('local',w.dropna(subset=['local_retention']))]:
   rec['panels'][k][label]={'rows':len(x),'islands':x.island_id.nunique(),'genera':x.genus.nunique(),'blocks':x.block.nunique(),'species_island_rows':int(x.n_species.sum()),'endemic_rows':int(x.endemic_n.sum())}
 (o/'support.json').write_text(json.dumps(rec,indent=2,default=lambda x:x.item()));print(json.dumps(rec,indent=2,default=lambda x:x.item()),flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
