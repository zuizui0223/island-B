"""Publish aggregate support and selected named numerical models only."""
import pathlib,json,gzip,pandas as pd
P=pathlib.Path(__file__).parent;O=P.parents[1]/'private_inputs/v208_owner';PR=P/'results';PR.mkdir(exist_ok=True)
d=json.load(gzip.open(O/'pair_results.json.gz','rt'));e=json.load(gzip.open(O/'complete_results.json.gz','rt'))
rr={};mm={};support={}
for label,v in [('direct',d),('complete',e)]:
 for k,m in v['moments'].items():
  a=k.split('/')
  if label=='direct':
   take=a[0] in ['all','oceanic','continental'] and a[1]=='congeners' and a[2] in ['m1','m2','m3'] and a[3] in ['simple','adjusted','geo','within_genus','strict500','assurance','pool_turnover']
  else:
   take=a[0] in ['all','oceanic','continental','oceanic_agree'] and a[1] in ['congeners','strict','disjoint'] and (a[2]=='climate_all' or (a[2] in ['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class'] and a[-1] in ['base','geo','within_genus']) or (a[2] in ['m1','m2','m3'] and a[-1]=='joint'))
  if take:rr[label+'/'+k]=v['results'][k];mm[label+'/'+k]=m;support[label+'/'+k]=v['support'][k]
receipt=dict(climate=d['receipt'],source=d['source'],base_carrier=d['descriptives']['all/congeners/m0']['all'],strict_carrier=d['descriptives']['all/strict/m0']['all'],same_species_carrier=d['descriptives']['all/same_species/m0']['all'],key_support={k:d['descriptives'][k] for k in ['all/congeners/m2','oceanic/congeners/m2','oceanic/strict/m1','oceanic/strict/m2','oceanic/congeners/m1']},complete_support={k:e['support'][k] for k in ['all/congeners/climate_all','oceanic/congeners/climate_all','oceanic/strict/climate_all','oceanic/congeners/db12_floral_symmetry/base','all/congeners/db12_floral_symmetry/base','all/congeners/m2/joint','oceanic/congeners/m2/joint']},replacement=json.load(open(O/'replacement_summary.json')),local_fits=len(d['moments'])+len(e['moments']),local_attempts=len(d['results'])+len(e['results']),github_fits=len(mm),coverage_rule=e['coverage_rule'])
q=pd.read_csv(O/'pair_carrier.csv.gz',low_memory=False)
receipt['carrier_total']=dict(pairs=len(q),different_species=int((~q.conspecific).sum()),units=len(q[['island_id','genus','block']].drop_duplicates()),island_pairs=q.island_id.nunique(),islands=q.island_id.str.split('|').explode().nunique(),genera=q.genus.nunique(),archipelagos=q.block.nunique(),strict=int(q.strict.sum()),oceanic_pairs=int(q.origin.eq('oceanic').sum()),strict_molecular_with_climate_m2=int((q.degree.ge(2)&q.climate.notna()&q.phylo_strict.eq(1)).sum()))
# Compact aggregate support, no individual taxa or island names.
(PR/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
b=gzip.compress(json.dumps(dict(results=rr,moments=mm,support=support),separators=(',',':'),allow_nan=False).encode(),mtime=0)
for f in PR.glob('primary_replay.part*'):f.unlink()
for i in range(0,len(b),60000):(PR/f'primary_replay.part{i//60000:02d}').write_bytes(b[i:i+60000])
print('fits',len(mm),'bytes',len(b))
