from pathlib import Path
import gzip,json,base64,hashlib
O=Path('private_inputs/v226_owner');H=Path(__file__).resolve().parent
r=json.load(gzip.open(O/'result226.json.gz'))
sources={x:json.load(gzip.open(O/(x+'_result226.json.gz'))) for x in ['weighted','weighted_local','morph']}
# Primary all-origin and oceanic pairs and rates; alternative phylogeny and
# gate/source robustness retained (limited export with >=4 clusters).
selected=[]
for k in r['moments']:
 if k.startswith('congener/') and (k.endswith('/full') or k.endswith('/reduced')):selected.append(k)
 if k.startswith('rates/') and '/GBOTB/' in k and '/BM/' in k and k.endswith(('/full','/within_arch')) and ('/climate/' in k or '/flower/' in k):selected.append(k)
 if k.startswith('rates/pooled/GBMB/') and '/1000/consensus/island/flower/BM/within_arch' in k:selected.append(k)
des={};summ={}
for label,z in [('core',r),*sources.items()]:
 for k,v in z['descriptive_moments'].items():
  if all(a['n']>=3 for a in v.values()):
   des[label+'/'+k]=v;summ[label+'/'+k]=z['summaries'][k]
v={'receipt':{'core':r['receipt'],**{k:z['receipt'] for k,z in sources.items()}},'fits':len(r['moments']),'attempts':len(r['models']),'summaries':summ,'models':{k:r['models'][k] for k in selected},'moments':{k:r['moments'][k] for k in selected},'descriptive_moments':des,'public_sources':[53254354960,53254554443,53254813181,53254918530]}
raw=gzip.compress(json.dumps(v,separators=(',',':'),allow_nan=False).encode(),mtime=0);R=H/'results';R.mkdir(exist_ok=True)
for a in R.glob('replay.part*'):a.unlink()
for i,j in enumerate(range(0,len(raw),45000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+45000]))
(R/'receipt.json').write_text(json.dumps({'receipt':v['receipt'],'fits':v['fits'],'attempts':v['attempts'],'public_sources':v['public_sources'],'replay_models':list(v['moments']),'descriptive_panels':list(des),'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
print('replay models',len(v['moments']),'descriptive panels',len(des),'chunks',len(list(R.glob('replay.part*'))))
