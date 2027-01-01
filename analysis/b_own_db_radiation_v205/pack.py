"""Public selection fixed by response family and specification; never by
direction or significance. Keep full design normal equations, selected
response columns, both clustered covariance matrices, and signed contrasts.
All full outcomes and models remain in authenticated owner checkpoint."""
import json,gzip,pathlib
O=pathlib.Path(__file__).resolve().parents[2]/'private_inputs/v205_owner'
p=pathlib.Path(__file__).parent/'results';p.mkdir(exist_ok=True)
rr={};mm={};r={}
for n in ['macro','geo','conditional']:
 d=json.load(gzip.open(O/(n+'_results.json.gz'),'rt'))
 r[n]={'attempts':len(d['results']),'fit':len(d['moments'])}
 if n=='macro':
  for k in ['receipt','panel_support','sensitivity']:r[k]=d[k]
 if n=='conditional':r['conditional_support']=d['support']
 for k,m in d['moments'].items():
  a=k.split('/');take=False
  if n=='macro':
   take=(a[1]=='climate' and '/'.join(a[2:]) in ['full/joint','full/size_conditioned','reduced/joint','old_common','new_common']) or (a[0]=='moderate' and a[1]=='dated' and '/'.join(a[2:])=='full/joint')
  elif n=='geo':take=(a[0]=='moderate' and a[1]=='climate' and '/'.join(a[2:])=='full/region/joint')
  else:take=('/'.join(a[1:]) in ['all/full/noregion','overlap/reduced/noregion','overlap/reduced/region'])
  if not take:continue
  keep=['endemic_log','climate_log','endemic_log_minus_climate_log']
  if n=='macro' and '/full/joint' in k:keep+=['nonendemic_log','endemic_odds','endemic_log_minus_nonendemic_log']
  if n=='macro' and '/dated/' in k:keep=['split_density','BM','OU','split_density_minus_BM','split_density_minus_OU']
  ix=[i for i,y in enumerate(m['outcomes']) if y in keep]
  assert ix
  m={**m,'outcomes':[m['outcomes'][i] for i in ix],'xy':[[a[i] for i in ix] for a in m['xy']],'meat':{s:[v[i] for i in ix] for s,v in m['meat'].items()}}
  q=d['results'][k];q={**q,'coefficients':{f:{y:v for y,v in ys.items() if y in keep} for f,ys in q['coefficients'].items()},'deletion_range':{f:v for f,v in q['deletion_range'].items() if f.split('|')[-1] in keep}}
  rr[n+'/'+k]=q;mm[n+'/'+k]=m
r['github_fits']=len(mm);r['local_fits']=sum(r[n]['fit'] for n in ['macro','geo','conditional'])
(p/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False))
b=gzip.compress(json.dumps(dict(results=rr,moments=mm),separators=(',',':'),allow_nan=False).encode(),mtime=0)
for f in p.glob('primary_replay.part*'):f.unlink()
for i in range(0,len(b),60000):(p/f'primary_replay.part{i//60000:02d}').write_bytes(b[i:i+60000])
print('selected',len(mm),'all',r['local_fits'])
