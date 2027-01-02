from pathlib import Path
import gzip,json,base64,hashlib
O=Path('private_inputs/v221_owner');H=Path(__file__).resolve().parent
r=json.load(gzip.open(O/'result221.json.gz'));p=json.load(gzip.open(O/'pair_age_result.json.gz'))
# Fixed primary matched rate model groups. Exact all fits remain in owner archive.
ks=[]
for k in r['moments']:
 if k.startswith('GBOTB/') and '/climate/oceanic/' in k and k.endswith('/geo'):ks.append(k)
 elif k.startswith('GBMB/500/') and '/climate/oceanic/' in k and k.endswith('/geo'):ks.append(k)
 elif k.startswith('GBOTB/500/island/climate/oceanic/') and k.endswith(('/FD','/geo_within_arch','/geo_n5')) and ('/BM/' in k or '/OU10/' in k):ks.append(k)
pk=[k for k in p['moments'] if k.startswith('GBOTB/') and '/allpairs/' in k and (
 (k.endswith('/joint/FD') and ('/broad/' in k or '/direct/all/between/' in k)) or
 (k.endswith(('/visitor/FD','/visitor/FD_within_arch','/visitor/age_FD')) and '/direct/' in k))]
v={'receipt':r['receipt'],'rates_attempted':len(r['models']),'rates_fitted':len(r['moments']),'pair_attempted':len(p['models']),'pair_fitted':len(p['moments']),'rates_summaries':r['summaries'],'pair_audit':json.loads((O/'pair_audit.json').read_text()),'exclusive':json.loads((O/'exclusive_receipt.json').read_text()),'exclusive_sisters':json.loads((O/'exclusive_sister_receipt.json').read_text()),'sources':json.loads(Path('private_inputs/v221_trees/receipt.json').read_text()),'models':{**{'rate/'+k:r['models'][k] for k in ks},**{'age/'+k:p['models'][k] for k in pk}},'moments':{**{'rate/'+k:r['moments'][k] for k in ks},**{'age/'+k:p['moments'][k] for k in pk}}}
raw=gzip.compress(json.dumps(v,separators=(',',':'),allow_nan=False).encode(),mtime=0)
R=H/'results';R.mkdir(exist_ok=True)
for f in R.glob('replay.part*'):f.unlink()
for i,j in enumerate(range(0,len(raw),45000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+45000]))
(R/'receipt.json').write_text(json.dumps({k:v[k] for k in ['receipt','rates_attempted','rates_fitted','pair_attempted','pair_fitted','pair_audit','exclusive','exclusive_sisters','sources']}|{'replay_models':list(v['models']),'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
print('models',len(v['models']),'compressed bytes',len(raw),'chunks',len(list(R.glob('replay.part*'))))
