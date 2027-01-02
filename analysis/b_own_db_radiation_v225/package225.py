from pathlib import Path
import gzip,json,base64,hashlib
O=Path('private_inputs/v225_owner');H=Path(__file__).resolve().parent
r=json.load(gzip.open(O/'result225.json.gz'));w=json.load(gzip.open(O/'weighted_result225.json.gz'));l=json.load(gzip.open(O/'weighted_local_result225.json.gz'))
desc={};summ={}
for label,z in [('direct',r),('weighted',w),('local',l)]:
 for k,v in z['descriptive_moments'].items():
  if all(a['n']>=3 for a in v.values()):
   desc[label+'/'+k]=v;summ[label+'/'+k]=z['summaries'][k]
v={'receipt':{'direct':r['receipt'],'weighted':w['receipt'],'local':l['receipt'],'traits':r['traits']},'fits':len(r['moments']),'attempts':len(r['models']),'summaries':summ,'models':{k:r['models'][k] for k in r['moments']},'moments':r['moments'],'descriptive_moments':desc,'public_source_run':53252976427}
raw=gzip.compress(json.dumps(v,separators=(',',':'),allow_nan=False).encode(),mtime=0);R=H/'results';R.mkdir(exist_ok=True)
for a in R.glob('replay.part*'):a.unlink()
for i,j in enumerate(range(0,len(raw),45000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+45000]))
(R/'receipt.json').write_text(json.dumps({'receipt':v['receipt'],'fits':v['fits'],'attempts':v['attempts'],'public_source_run':v['public_source_run'],'replay_models':list(v['moments']),'descriptive_panels':list(desc),'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
print('replay models',len(v['moments']),'descriptive panels',len(desc),'chunks',len(list(R.glob('replay.part*'))))
