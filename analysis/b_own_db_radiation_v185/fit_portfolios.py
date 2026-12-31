"""Matched raw and degree-conditioned reference portfolios; fixed sister-region bridge."""
import argparse,pathlib,json,sys,importlib.util,gzip
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('v184_fit',ROOT/'b_own_db_radiation_v184'/'fit_partition.py')
f184=importlib.util.module_from_spec(spec);spec.loader.exec_module(f184)
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v179'))
from fit import fit as macro_fit, BASE,eff
from portfolio_metrics import metrics,expected,selftest
NAME=['same_guild_backup','worst_guild_retention','half_identity_guild_retention']
GEO=f184.GEO
BASE_E=['background_FD','bg_visitors','bg_plants','bg_classified','log_degree','degree_sq','focal_classified']
def count(d):return dict(**f184.count(d),plants=d.species.nunique() if 'species' in d else None)
def main(p,out):
 d=pd.read_csv(p/'v185_portfolios.csv.gz');d['degree_sq']=d.log_degree**2
 d['between_minus_within']=d.worst_guild_retention-d.same_guild_backup
 d['expected_between_minus_within']=d.expected_worst_guild_retention-d.expected_same_guild_backup
 d['excess_between_minus_within']=d.between_minus_within-d.expected_between_minus_within
 ec={};em={};des={}
 def add(k,q,y,c,term='background_FD',within=False,inter=None):
  a,b=f184.fit(q,y,c,term,within,inter);ec[k]=a
  if b is not None:em[k]=b
 def summary(q,ks):
  v=q.groupby(['island_id','study'])[ks].mean().groupby('island_id').mean()
  return {**count(q),'equal_island_means':{k:float(x) for k,x in v.mean().items() if np.isfinite(x)}}
 for scope,w in d.groupby('scope'):
  # Include singleton portfolios as raw sensitivity (worst loss gives 0),
  # half-identity loss undefined as a destructive stress for one identity.
  for label,q in [('allraw',w),('degree2',w[w.degree.ge(2)&w.expected_same_guild_backup.notna()]),('degree3',w[w.degree.ge(3)&w.expected_same_guild_backup.notna()]),('degree2_any',w[w.degree.ge(2)])]:
   if q.empty:continue
   axes=NAME+['between_minus_within']
   if label in ['degree2','degree3']:axes=axes+['expected_'+k for k in axes]+['excess_'+k for k in axes]
   if label=='allraw':axes=[k for k in axes if k!='half_identity_guild_retention']
   des[scope+'/'+label]=summary(q,axes+['background_FD','degree'])
   # Matched network-level outcomes follow v184; plant-level analysis as sensitivity.
   for spec,c in [('geography',BASE_E+GEO),('baseline',BASE_E)]:
    z=q.dropna(subset=c+axes).copy()
    a=z.groupby(['island_id','study','block'])[list(dict.fromkeys(c+axes))].mean().reset_index()
    for y in axes:add(f'{scope}/{label}/{spec}/{y}',a,y,c)
   if label=='degree2':
    z=q.dropna(subset=BASE_E+GEO+axes).copy()
    for y in ['same_guild_backup','worst_guild_retention','between_minus_within','excess_same_guild_backup','excess_worst_guild_retention','excess_between_minus_within']:
     add(f'{scope}/{label}/plant/{y}',z,y,BASE_E+GEO)
 # Focal source-coded or quantitative autofertility; not measured locally.
 from carrier import assurance,species
 a,_=assurance(p,d[['species']].drop_duplicates())
 raw=pd.read_excel(p/'v182_sources/threatened_AF_2633_upload.xlsx','PL_data')
 raw['species']=raw.Species_accepted_names.map(lambda x:species(str(x).replace('_',' ')));raw['code']=raw.AF.map({'yes':1.,'no':0.})
 s=raw.dropna(subset=['species','code']).groupby('species').code.agg(['nunique','first']);code=s[s['nunique'].eq(1)]['first'].to_dict()
 d['AF_code']=d.species.map(code);d['AF_rank']=d.species.map(a.assurance_rank.to_dict())
 for ax in ['AF_code','AF_rank']:
  z=d[d.scope.eq('visitation')&d.degree.ge(2)&d[ax].notna()].copy()
  des['assurance/'+ax]=summary(z,[ax,'same_guild_backup','worst_guild_retention','background_FD'])
  for y in ['same_guild_backup','worst_guild_retention','between_minus_within']:
   # Focal comparison within source-study/island, binary/rank separate.
   add(f'assurance/{ax}/{y}',z,y,[ax]+BASE_E,ax,True,('background_FD',ax))
 # Fixed sister-region bridge. No focal plants used in context.
 C=pd.read_csv(p/'v185_region_context.csv.gz')
 F=pd.read_csv(p/'v182_af_coded_pairs.csv.gz');assert len(F)==5424
 mr={};mm={};support={}
 def ma(k,q,y,c,it=()):
  m,r=macro_fit(q,y,c,it,mode='region',yscale=False);mr[k]=r
  if m is not None:mm[k]=m
 def zz(x):return (x-x.mean())/x.std(ddof=0) if x.std(ddof=0)>1e-10 else np.nan
 for prot,ff in F.groupby('protocol'):
  a=ff.merge(C[C.protocol.eq(prot)],on=['protocol','region','genus'],how='inner',validate='many_to_one')
  for scope,w in [('one',a),('two',a[a.covered_islands.ge(2)])]:
   w=w[w.feasible_width.gt(0)].copy()
   w['between_minus_within']=w.worst_guild_retention-w.same_guild_backup
   # Contextual raw portfolio outcomes, degree and background guild FD both adjusted.
   core=BASE+['n_islands','coverage','bg_visitors','bg_plants','bg_classified','mean_degree','mean_focal_classified','background_FD','min_occupancy','max_occupancy','same_guild_backup','worst_guild_retention']
   # Need same matched rows for geography/niche contrast.
   for ax in ['flower_color_augmented','global_guild','climate_union']:
    c=list(dict.fromkeys(core+eff(ax)))
    z=w.dropna(subset=c+[ax,'excess_weighted']).copy()
    z['geo']=zz(z.excess_weighted);z['niche']=zz(np.log1p(z[ax]/.01) if ax=='climate_union' else z[ax]);z['contrast']=z.geo-z.niche
    key=f'{prot}/{scope}/{ax}'
    for y in ['geo','niche','contrast']:ma(key+'/'+y,z,y,c)
    # Contextual assurance interaction (not focal experimental assay).
    ca=c+['assurance_rank','assurance_rank_n'];z=w.dropna(subset=ca+[ax,'excess_weighted']).copy()
    z['geo']=zz(z.excess_weighted);z['niche']=zz(np.log1p(z[ax]/.01) if ax=='climate_union' else z[ax]);z['contrast']=z.geo-z.niche
    for y in ['geo','niche','contrast']:ma(key+'/assurance/'+y,z,y,ca,[('same_guild_backup','assurance_rank'),('worst_guild_retention','assurance_rank')])
 rec={'ecology_attempted':len(ec),'ecology_fitted':len(em),'macro_attempted':len(mr),'macro_fitted':len(mm),'descriptive':des,'ecology_models':ec,'ecology_moments':em,'macro_models':mr,'macro_moments':mm}
 (out/'models.json').write_text(json.dumps(rec,indent=2,allow_nan=False,default=lambda x:x.item()))
 # only aggregate moments, split gzip to satisfy Git blob connector limits
 raw=gzip.compress(json.dumps(rec,separators=(',',':'),allow_nan=False,default=lambda x:x.item()).encode(),mtime=0)
 for i in range(0,len(raw),45000):(out/f'models.json.gz.part{i//45000:02d}').write_bytes(raw[i:i+45000])
 print({k:v for k,v in rec.items() if k.endswith(('attempted','fitted'))},flush=True)
 for k,r in ec.items():
  if r['status']=='fit' and ('/degree2/geography/' in k or k.startswith('assurance/')):
   print(k,r['islands'],r['blocks'],r['coefficients'],flush=True)
 for k,r in mr.items():
  if k.endswith('/contrast'):print(k,r['status'],r['n'],r['blocks'],flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);v=a.parse_args();main(v.private,v.out)
