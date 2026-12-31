"""Fixed v177 roster, exact paired measured species, nonfocal genus context."""
import argparse, pathlib, sys, json, hashlib
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v177'),str(ROOT/'b_own_db_radiation_v176')]
from focal import add_external
from carrier import readmaster,assurance

def pairs(p):
 q=pd.read_csv(p/'v177_pairs.csv.gz'); assert len(q)==5424
 n,_=readmaster(p)
 a,_=assurance(p,n); a,receipt=add_external(a,p/'v177_sources')
 native=set(n.species); assert a.index.is_unique
 fields={
  'rank':('assurance_rank','genetic_selfing'),
  'FS':('FS','genetic_selfing'),
  'Rodger':('Rodger','genetic_selfing'),
  'both_sources':('assurance_rank','genetic_selfing'),
  'Moeller':('assurance_rank','genetic_Moeller'),
  'Whitehead':('assurance_rank','genetic_Whitehead'),
  'Prior':('assurance_rank','genetic_Prior')
 }
 keep={}
 for key,(af,gs) in fields.items():
  t=a[[af,gs]].dropna().copy()
  if key=='both_sources':t=t.loc[t.index.intersection(a.dropna(subset=['FS','Rodger']).index)]
  # Both variables must be measured in the exact same set; mean each with
  # the same species weights. Both are not necessarily from same population.
  t=t.loc[t.index.intersection(native)].rename(columns={af:'RA',gs:'GS'})
  keep[key]=t
 print('matched native species', {k:len(v) for k,v in keep.items()},flush=True)
 rec={'sources':receipt,'matched':{k:{'native_species':len(v),'genera':len(set(s.split()[0] for s in v.index)),'correlation':float(v.RA.corr(v.GS)) if len(v)>2 else None} for k,v in keep.items()},'roster':{},'supports':{},'source_sha256':hashlib.sha256((p/'v177_sources/meyer_Input_Data_MS.xlsx').read_bytes()).hexdigest()}
 # Same complete-linkage geography as v175–177.
 geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str});r=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(r[:,0])*np.cos(r[:,1]),np.cos(r[:,0])*np.sin(r[:,1]),np.sin(r[:,0])]
 Z=linkage(pdist(xyz),method='complete'); print('region linkage complete',flush=True)
 rows=[]
 for dist in [250,500]:
  geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')
  rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
  nr=n.assign(region=n.island_id.map(rm))[['region','species','genus']].drop_duplicates()
  assert nr.region.notna().all()
  z=q[q.protocol.eq('range'+str(dist))]
  rec['roster'][str(dist)]={'rows':len(z),'unique_pairs':z.pair_key.nunique(),'regions':z.region.nunique(),'disjoint':int(z.disjoint.sum())}
  regional={k:nr.merge(t,left_on='species',right_index=True,how='inner') for k,t in keep.items()}
  for (region,genus),dd in z.groupby(['region','genus']):
   row={'region':region,'genus':genus}
   for key,t in regional.items():
    v=t[t.region.eq(region)&t.genus.ne(genus)]
    assert v.species.is_unique
    m=len(v);g=v.genus.nunique()
    row[f'{key}_n_species']=m;row[f'{key}_n_genera']=g
    if m>=2 and g>=2:
     row[f'{key}_RA']=v.RA.mean();row[f'{key}_GS']=v.GS.mean()
     row[f'{key}_log_n']=np.log1p(m)
   rows.append(row)
  print('scale generated',dist,'rows',len(z),flush=True)
 d=q.merge(pd.DataFrame(rows),on=['region','genus'],how='left',validate='many_to_one')
 assert d.pair_key.equals(q.pair_key) and d.protocol.equals(q.protocol)
 for prot,s in d.groupby('protocol'):
  rec['supports'][prot]={}
  for key in keep:
   rec['supports'][prot][key]={}
   for min_n in [2,3,5]:
    x=s[s[f'{key}_n_species'].ge(min_n)&s[f'{key}_n_genera'].ge(2)]
    w=x.dropna(subset=['flower_color_augmented','global_guild','FD_projected'])
    rec['supports'][prot][key][str(min_n)]={'rows':len(x),'unique_pairs':x.pair_key.nunique(),'regions':x.region.nunique(),'color_guild_rows':len(w),'color_guild_pairs':w.pair_key.nunique(),'color_guild_regions':w.region.nunique(),'color_guild_blocks':w.block.nunique()}
 d.to_csv(p/'v178_pairs.csv.gz',index=False)
 (p/'v178_matched_receipt.json').write_text(json.dumps(rec,indent=2,allow_nan=False))
 print(json.dumps(rec['supports'],indent=2),flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);pairs(a.parse_args().private)
