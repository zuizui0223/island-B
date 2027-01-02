"""Actual exclusion versus assisted outcrossing, and nonfocal assurance × backup.
B-only. Do not interpret GloPL Bagout as autonomous; it is hand-outcrossed."""
from pathlib import Path
import sys,zipfile,gzip,json,itertools
from functools import lru_cache
import pandas as pd,numpy as np
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v227_owner';O.mkdir(exist_ok=True)
for v in ['193','226','224','221','220','216']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from point_join import exact_points
from model226 import Pools
from rates221 import geo_data
from model220 import fit,summary
def tax(s):
 return s.astype(str).str.replace('_',' ',regex=False).str.strip().str.split().str[:2].str.join(' ')
def assay():
 z=zipfile.ZipFile(P/'restore_v197/v197_experiments.zip')
 r=pd.read_csv(z.open('rodger/S3_pc_publish.csv'),encoding='latin1',low_memory=False)
 b=pd.read_csv(z.open('glopl/GloPL_with_id_updated_ES.csv'),encoding='latin1',low_memory=False)
 # Rodger: raw auto/open matched within study. No truncation of absolute signed contrast.
 r=r[r.alien.eq('native')].copy();r['species']=tax(r['genus.species']);r['point_id']='R'+r['pc.unique.number'].astype(str)
 rr=r[['point_id','species','study','latitude','longitude','auto.fs.x','open.fs.x']].rename(columns={'auto.fs.x':'absent','open.fs.x':'natural'})
 rr=rr.dropna(subset=['absent','natural']).copy();rr['endpoint']='exclusion_fruit'
 # Other original endpoints remain separate. Cannot combine per-fruit and per-plant seed numbers.
 other=[]
 for c in ['spofl','spofr','spfl','spfr','spp']:
  k=r[['point_id','species','study','latitude','longitude',f'auto.{c}.x',f'open.{c}.x']].rename(columns={f'auto.{c}.x':'absent',f'open.{c}.x':'natural'}).dropna(subset=['absent','natural']).copy()
  k['endpoint']='exclusion_'+c;other.append(k)
 rr=pd.concat([rr,*other],ignore_index=True)
 rr=rr[rr.absent.ge(0)&rr.natural.ge(0)&rr[['absent','natural']].max(axis=1).gt(0)].copy()
 rr['comparison']='auto_vs_open';rr['reference']=rr.natural
 # GloPL: Bagout is BAGGED HAND OUTCROSS, never unassisted reproduction.
 b['species']=tax(b.Species_accepted_names);b['point_id']='G'+b.unique_number.astype(str);b['study']=b.unique_study_number.astype(str)
 pp=[]
 for suffix in ['FS','SO','SPFR','SPFL','SPP']:
  for mode in ['Sup','Bagout']:
   c=b[['point_id','species','study','Latitude','Longitude',f'Natural_X_{suffix}',f'{mode}_X_{suffix}','Included_Bennett_et_al_meta_analysis']].rename(columns={'Latitude':'latitude','Longitude':'longitude',f'Natural_X_{suffix}':'natural',f'{mode}_X_{suffix}':'reference'})
   c=c[c.Included_Bennett_et_al_meta_analysis.eq('yes')].drop(columns='Included_Bennett_et_al_meta_analysis').dropna(subset=['natural','reference']).copy()
   c=c[c.natural.ge(0)&c.reference.ge(0)&c[['natural','reference']].max(axis=1).gt(0)]
   c['comparison']=mode+'_vs_open';c['endpoint']='addition_'+suffix;pp.append(c)
 pp=pd.concat(pp,ignore_index=True);a=pd.concat([rr,pp],ignore_index=True)
 a['genus']=a.species.str.split().str[0];a['signed_gain']=np.where(a.comparison.eq('auto_vs_open'),(a.natural-a.absent)/a[['natural','absent']].max(axis=1),(a.reference-a.natural)/a[['reference','natural']].max(axis=1))
 a['retained']=np.where(a.comparison.eq('auto_vs_open'),1-a.signed_gain.clip(lower=0),np.nan)
 a['sufficiency']=np.where(a.comparison.ne('auto_vs_open'),1-a.signed_gain.clip(lower=0),np.nan)
 # exact original experiment coordinates, no nearest assignment; confirm native roster.
 pts=a[['point_id','longitude','latitude']].drop_duplicates().dropna();pts=pts[pts.longitude.between(-180,180)&pts.latitude.between(-90,90)]
 assert not pts.point_id.duplicated().any()
 j=exact_points(pts,P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
 a=a.merge(j,on='point_id',validate='many_to_one')
 return a,{'rodger_comparison_rows':len(rr),'glopl_comparison_rows':len(pp),'exact_point_ids':len(j),'exact_comparison_rows':len(a)}
def maps_data():
 files={'expanded':P/'restore_v212/v212_owner/expanded_bag_cross.csv.gz','raz':P/'restore_v212/v212_owner/raz_bag_cross.csv.gz','raz_fruit':P/'restore_v212/v212_owner/raz_fruit.csv.gz','raz_seed':P/'restore_v212/v212_owner/raz_seed.csv.gz'}
 m={}
 for k,f in files.items():
  d=pd.read_csv(f);assert not d.species.duplicated().any();assert d.value.between(0,1).all();m[k]=dict(zip(d.species,d.value))
 return m
def main():
 geo,_=geo_data();ge=geo.set_index('island_id');n=pd.read_csv(P/'v216_owner/native216.csv.gz').drop_duplicates(['island_id','species'])
 n=n[n.island_id.isin(ge.index)].copy();ng={k:v for k,v in n.groupby('island_id')};m=maps_data()
 l=pd.read_csv(P/'v224_owner/named224.csv.gz');pl=Pools(l,['island_id'])
 z=pd.read_csv(P/'v216_owner/named216.csv.gz').merge(l[['island_id','species','visitor_key','guild']].drop_duplicates(),on=['island_id','species','visitor_key','guild'],how='inner')
 z=z[['island_id','study','species','genus','visitor_key','guild']].drop_duplicates();pp=Pools(z,['island_id','study']);stud={}
 for u,s in pp.tables:stud.setdefault(u,[]).append(s)
 # Exact flora-based trait context: plants measured elsewhere may be included,
 # but only observed native species; exclude focal genus. Equal genus weighting.
 @lru_cache(None)
 def nonfocal(i,g,typ,source='flora'):
  d=ng.get(i)
  if d is None:return None
  d=d[~d.genus.isin(g.split('|'))]
  if source=='network':
   if (i,) not in pl.tables:return None
   d=d[d.species.isin(pl.tables[i,].species)]
  sp=d.species.map(m[typ]);w=d.assign(af=sp).dropna(subset=['af'])
  if len(w)<3 or w.genus.nunique()<3:return None
  return dict(af=float(w.groupby('genus').af.mean().mean()),af_species=float(w.af.mean()),af_n=len(w),af_genera=w.genus.nunique(),af_cov=len(w)/len(d))
 @lru_cache(None)
 def local_ctx(i,g,mode):
  if mode=='pooled':return pl.pool((i,),tuple(g.split('|')))
  ss=[pp.pool((i,s),tuple(g.split('|'))) for s in stud.get(i,[])];ss=[x for x in ss if x is not None]
  return {k:float(np.mean([x[k] for x in ss])) for k in ['backup','backup_null','backup_excess','fd','poolrich','pooldegree']} if ss else None
 # The raw assay is separately assigned to its actual island and native species.
 a,rec=assay();a=a.merge(n[['island_id','species','status_known','strict']],on=['island_id','species'],validate='many_to_one')
 a=a.merge(geo[['island_id','archipelago','ori','origin_gift','origin_manual','area','outer','frag250','het','nearest']],on='island_id',validate='many_to_one')
 a['block']=a.archipelago;a['origin']=a.ori;a['consensus']=a.origin_gift.eq('oceanic')&a.origin_manual.eq('oceanic')
 a['af_raz']=a.species.map(m['raz']);a['af_expanded']=a.species.map(m['expanded'])
 a.to_csv(O/'local_assays227.csv.gz',index=False)
 rec.update({'native_assay_rows':len(a),'native_assay_species':a.species.nunique(),'native_assay_islands':a.island_id.nunique(),'native_assay_archipelagos':a.block.nunique(),'native_assay_by_comparison':a.groupby('comparison').agg(rows=('species','size'),species=('species','nunique'),islands=('island_id','nunique'),archipelagos=('block','nunique')).to_dict('index')})
 local=[]
 for (i,g),w in a.groupby(['island_id','genus']):
  for mode in ['pooled','source_local']:
   c=local_ctx(i,g,mode)
   if c is not None:
    local.extend(w.assign(context=mode,**{k:c[k] for k in ['backup','backup_null','backup_excess','fd','poolrich','pooldegree']}).to_dict('records'))
 local=pd.DataFrame(local);local.to_csv(O/'assays_network227.csv.gz',index=False)
 # Pair exact common carriers: nonfocal contexts both endpoints, separate
 # focal AF only when both species have measurements. Do not use one endpoint as both.
 pair=pd.read_csv(P/'v226_owner/pairs226.csv.gz');com=pd.read_csv(P/'v226_owner/community226.csv.gz',low_memory=False);com=com[com.congener].copy()
 plist=[]
 for scope,d in [('congener',pair[~pair.conspecific]),('same_species',pair[pair.conspecific]),('source_local_congener',com)]:
  for typ in ['expanded','raz','raz_fruit','raz_seed']:
   for x in d.itertuples(index=False):
    p=nonfocal(x.i,x.genus,typ);q=nonfocal(x.j,x.genus,typ)
    af1=m[typ].get(x.sa,np.nan);af2=m[typ].get(x.sb,np.nan)
    if p is None or q is None:continue
    plist.append(dict(x._asdict())|dict(scope=scope,trait_source=typ,af=(p['af']+q['af'])/2,af_min=min(p['af_n'],q['af_n']),af_cov=(p['af_cov']+q['af_cov'])/2,af1=af1,af2=af2,af_pair=(af1+af2)/2,af_gap=abs(af1-af2)))
 pa=pd.DataFrame(plist);pa.to_csv(O/'pairs227.csv.gz',index=False)
 # Macro rates: AF context computed for SAME eligible network islands as v226,
 # not averaged over islands with no measured visitor support.
 r=pd.read_csv(P/'v226_owner/rates226.csv.gz');cache=[]
 for (mode,scale,u,gen),w in r.groupby(['context','scale','i','genus']):
  ii=[u] if scale=='island' else geo.loc[geo.reg.eq(u),'island_id'].tolist()
  kk=[i for i in ii if local_ctx(i,gen,mode) is not None]
  assert len(kk)==w.n_network_islands.iloc[0]
  for typ in m:
   for carrier in ['flora','network']:
    vv=[nonfocal(i,gen,typ,carrier) for i in kk];vv=[v for v in vv if v is not None]
    if not vv:continue
    cache.append(dict(context=mode,scale=scale,i=u,genus=gen,trait_source=typ,af_carrier=carrier,af=float(np.mean([v['af'] for v in vv])),af_species=float(np.mean([v['af_species'] for v in vv])),af_min=min(v['af_n'] for v in vv),af_cov=float(np.mean([v['af_cov'] for v in vv])),af_network_coverage=len(vv)/len(kk),af_islands=len(vv)))
 rates=r.merge(pd.DataFrame(cache),on=['context','scale','i','genus'],validate='many_to_many')
 rates.to_csv(O/'rates227.csv.gz',index=False)
 rec.update({'assays_network_rows':len(local),'assays_network_species':local.species.nunique(),'assays_network_islands':local.island_id.nunique(),'assays_network_archipelagos':local.block.nunique(),'pair_rows':len(pa),'rate_rows':len(rates),'rate_unique_contexts':rates[['scale','i','genus']].drop_duplicates().shape[0],'species_traits':{k:len(v) for k,v in m.items()}})
 (O/'receipt227.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2),flush=True)
if __name__=='__main__':main()
