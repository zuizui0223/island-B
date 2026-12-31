"""Sensitivity: verified synonym crosswalk and original seed-per-flower AF.
No trait is inferred from compatibility, pollen supplementation, or genetic structure."""
import argparse, pathlib,sys,zipfile,json
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v177'),str(ROOT/'b_own_db_radiation_v176')]
from focal import add_external
from carrier import readmaster,assurance
from restore_pairs import fs_source

def expand(p):
 d=pd.read_csv(p/'v178_pairs.csv.gz');n,_=readmaster(p);native=set(n.species);a,_=assurance(p,n)
 x=fs_source(p)['Autofertility_index_SFL'].rename('SFL');a=a.join(x,how='outer');a,_=add_external(a,p/'v177_sources')
 # Unambiguous synonyms independently accepted by the existing taxonomic audit;
 # conflicts excluded; do not map names already present in native ledger.
 zz=[]
 with zipfile.ZipFile(p/'master.zip') as z:
  for f in [v for v in z.namelist() if 'name_match_audit' in v]:
   q=pd.read_csv(z.open(f),compression='gzip',low_memory=False)
   q=q[q.match_status.eq('matched')&q.name_match_method.eq('gbif_exact_synonym_to_accepted')].dropna(subset=['source_scientific_name','accepted_species'])
   zz.append(q[['source_scientific_name','accepted_species']])
 m=pd.concat(zz).drop_duplicates()
 m=m[~m.source_scientific_name.isin(native)&m.accepted_species.isin(native)]
 m=m[m.groupby('source_scientific_name').accepted_species.transform('nunique').eq(1)].drop_duplicates('source_scientific_name')
 mapping=m.set_index('source_scientific_name').accepted_species.to_dict()
 cols=['FS','Rodger','SFL','genetic_Moeller','genetic_Whitehead','genetic_Prior','genetic_selfing','assurance_rank']
 # Keep source values separately. Exact accepted-name observation always has precedence;
 # median among synonym-only original labels, never treat as independent measurements.
 t=a[cols].copy();src=t.index.to_series().map(mapping).fillna(t.index.to_series());t['accepted']=src
 def resolve(v,col):
  rows=v[col].dropna()
  if v.name in rows.index:return rows.loc[v.name]
  return rows.median()
 native_rows=t[t.accepted.isin(native)]
 merged=pd.DataFrame({c:native_rows.groupby('accepted').apply(lambda v:resolve(v,c),include_groups=False) for c in cols})
 # Robust repeat of original global source ranking, using exact+synonym source records.
 # For broader endpoint use existing original source ranks (within-source) with equal
 # weights for Razanajatovo FS+SFL jointly and Rodger, so no duplicate-source advantage.
 r=a[['FS','SFL','Rodger']].rank(pct=True)
 r['FS_RANK']=r[['FS','Rodger']].mean(axis=1)
 r['AF_EXT']=pd.concat([r[['FS','SFL']].mean(axis=1),r.Rodger],axis=1).mean(axis=1)
 r['accepted']=src
 sub=r[r.accepted.isin(native)]
 for c in ['FS_RANK','AF_EXT']:merged[c]=sub.groupby('accepted').apply(lambda v:resolve(v,c),include_groups=False)
 exact=a.loc[a.index.intersection(native)]
 exact_r=r.loc[r.index.intersection(native)]
 spec={'syn_rank':merged[['FS_RANK','genetic_selfing']].rename(columns={'FS_RANK':'RA','genetic_selfing':'GS'}),
       'ext_rank':pd.concat([exact_r.AF_EXT.rename('RA'),exact.genetic_selfing.rename('GS')],axis=1),
       'syn_ext_rank':merged[['AF_EXT','genetic_selfing']].rename(columns={'AF_EXT':'RA','genetic_selfing':'GS'}),
       'SFL':exact[['SFL','genetic_selfing']].rename(columns={'SFL':'RA','genetic_selfing':'GS'})}
 spec={k:v.dropna() for k,v in spec.items()}
 rec={'verified_synonyms':len(mapping),'sources':{k:{'native_species':len(v),'genera':len(set(s.split()[0] for s in v.index)),'corr':float(v.RA.corr(v.GS)) if len(v)>2 else None} for k,v in spec.items()},'supports':{}}
 print('expanded paired species',rec['sources'],flush=True)
 geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str});r=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(r[:,0])*np.cos(r[:,1]),np.cos(r[:,0])*np.sin(r[:,1]),np.sin(r[:,0])];Z=linkage(pdist(xyz),method='complete')
 partial=[]
 for dist in [250,500]:
  geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance');rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
  nr=n.assign(region=n.island_id.map(rm))[['region','species','genus']].drop_duplicates()
  u=d[d.protocol.eq('range'+str(dist))][['region','genus']].drop_duplicates().reset_index(drop=True)
  for key,v in spec.items():
   z=nr.merge(v,left_on='species',right_index=True,how='inner');assert not z.duplicated(['region','species']).any()
   # Species counts and sums are subtracted for focal genus, exactly equal species weights.
   total=z.groupby('region').agg(n=('species','size'),g=('genus','nunique'),a=('RA','sum'),s=('GS','sum')).reset_index()
   focal=z.groupby(['region','genus']).agg(fn=('species','size'),fa=('RA','sum'),fs=('GS','sum')).reset_index()
   h=u.merge(total,on='region',how='left').merge(focal,on=['region','genus'],how='left').fillna(0)
   ns=h.n-h.fn;ng=h.g-h.fn.gt(0)
   u[key+'_n_species']=ns.astype(int);u[key+'_n_genera']=ng.astype(int)
   valid=(ns>=2)&(ng>=2);u[key+'_log_n']=np.log1p(ns).where(valid)
   u[key+'_RA']=((h.a-h.fa)/ns.where(ns.gt(0))).where(valid);u[key+'_GS']=((h.s-h.fs)/ns.where(ns.gt(0))).where(valid)
  partial.append(u)
 d=d.merge(pd.concat(partial,ignore_index=True),on=['region','genus'],how='left',validate='many_to_one')
 assert len(d)==5424
 for prot,s in d.groupby('protocol'):
  rec['supports'][prot]={}
  for key in spec:
   rec['supports'][prot][key]={}
   for m in [2,3,5]:
    x=s[s[key+'_n_species'].ge(m)&s[key+'_n_genera'].ge(2)];w=x.dropna(subset=['flower_color_augmented','global_guild','FD_projected'])
    rec['supports'][prot][key][str(m)]={'rows':len(x),'regions':x.region.nunique(),'color_guild_rows':len(w),'color_guild_pairs':w.pair_key.nunique(),'color_guild_regions':w.region.nunique(),'color_guild_blocks':w.block.nunique()}
 d.to_csv(p/'v178_expanded_pairs.csv.gz',index=False)
 (p/'v178_expanded_receipt.json').write_text(json.dumps(rec,indent=2,allow_nan=False))
 print(json.dumps(rec['supports'],indent=2),flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);expand(a.parse_args().private)
