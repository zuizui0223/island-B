"""Select only a prespecified primary specification and named sensitivity
models for GitHub numerical replay. All owner moments stay sealed."""
import gzip,json,pathlib
P=pathlib.Path(__file__).parent;O=P.parents[1]/'private_inputs/v207_owner';PR=P/'results';PR.mkdir(exist_ok=True)
rr={};mm={};receipt={'crosswalk':json.load(open(O/'crosswalk_receipt.json'))}
for name in ['origin','extension']:
 d=json.load(gzip.open(O/(name+'_results.json.gz'),'rt'))
 receipt[name]={'attempts':len(d['results']),'fits':len(d['moments']),'support':d.get('support',{}),'sensitivity':d.get('sensitivity',{}),'selected_slopes':{}}
 for k,m in d['moments'].items():
  a=k.split('/');lev,panel=a[:2];tail='/'.join(a[2:])
  if name=='origin':
   take=(panel in ['climate','full'] and tail in ['classified/full/origin','classified/full/size','classified/reduced/origin','common_FD/full/origin','common_genus/full/origin','oceanic/full/joint','continental/full/joint','classified/full/assurance_origin','classified/full/origin_history']) or (panel=='climate' and tail in ['alternative/origin_agree/full/origin','alternative/origin_documented/full/origin','alternative/origin_gift/full/origin']) or (panel in ['dated','color_augmented'] and tail=='classified/full/origin')
  else:take=(panel in ['climate','full'] and tail in ['origin_manual/full/quadratic','origin_manual/full/age_adjusted','origin_manual/full/archipelago_cluster','origin_agree/full/quadratic'])
  if not take:continue
  keep=['endemic_log','nonendemic_log','endemic_odds','endemic_log_minus_nonendemic_log']
  if panel!='full':keep+=['climate_log','endemic_log_minus_climate_log']
  if panel=='dated':keep+=['split_density','BM','OU','split_density_minus_BM','split_density_minus_OU']
  if panel=='color_augmented':keep+=['floral','endemic_log_minus_floral']
  ix=[i for i,y in enumerate(m['outcomes']) if y in keep];assert ix
  m={**m,'outcomes':[m['outcomes'][i] for i in ix],'xy':[[a[i] for i in ix] for a in m['xy']],'meat':{s:[v[i] for i in ix] for s,v in m['meat'].items()}}
  q=d['results'][k];q={**q,'coefficients':{f:{y:v for y,v in ys.items() if y in keep} for f,ys in q['coefficients'].items()},'deletion_range':{f:v for f,v in q['deletion_range'].items() if f.split('|')[-1] in keep}}
  rr[name+'/'+k]=q;mm[name+'/'+k]=m
  if k in d.get('slopes',{}):receipt[name]['selected_slopes'][k]=d['slopes'][k]
receipt['github_fits']=len(mm);receipt['local_fits']=sum(receipt[n]['fits'] for n in ['origin','extension']);receipt['sources']={'Schrader_2024':'10.6084/m9.figshare.24448108.v1','Roeble_2024':'10.1038/s41467-024-51556-7 Supplementary Data 3','related_SAR_repo':'txm676/global_plant_ISAR@28777a620668c9bfef9cd2930b918680eacae84c'}
# Source provenance and support; variable labels only, not private rows.
(PR/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
b=gzip.compress(json.dumps(dict(results=rr,moments=mm),separators=(',',':'),allow_nan=False).encode(),mtime=0)
for f in PR.glob('primary_replay.part*'):f.unlink()
for i in range(0,len(b),60000):(PR/f'primary_replay.part{i//60000:02d}').write_bytes(b[i:i+60000])
print('selected',len(mm),'all',receipt['local_fits'])
