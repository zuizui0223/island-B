from pathlib import Path
import gzip,json,base64,hashlib
O=Path('private_inputs/v220_owner');H=Path(__file__).resolve().parent
v=json.load(gzip.open(O/'result220.json.gz'))
# Publish only non-identifying sufficient statistics for pre-selected main families.
keys=[k for k in v['moments'] if (k.startswith('climate_pair/') or '/main/' in k and (k.endswith(('/geo','/geo_within_arch','/geo_null')) and k.startswith('broad/') or k.endswith(('/joint','/joint_within_arch','/conditional_tax')) and k.startswith('direct_m') or k.endswith('/joint') and k.startswith('broad/')) or k in ['broad/oceanic/coverage50/frag250/geo','direct_m2/all/main/frag250/equal_arch','direct_m2/all/coverage50/frag250/joint'])]
z={'receipt':v['receipt'],'summaries':v['summaries'],'attempted':len(v['models']),'fitted':len(v['moments']),'models':{k:v['models'][k] for k in keys},'moments':{k:v['moments'][k] for k in keys}}
raw=gzip.compress(json.dumps(z,allow_nan=False,separators=(',',':')).encode(),mtime=0)
R=H/'results';R.mkdir(exist_ok=True)
for f in R.glob('replay.part*'):f.unlink()
# sufficiently small for connector
for i,j in enumerate(range(0,len(raw),45000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+45000]))
(R/'receipt.json').write_text(json.dumps({'receipt':z['receipt'],'attempted':z['attempted'],'fitted':z['fitted'],'replay_models':keys,'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
print('models',len(keys),'bytes',len(raw),'chunks',len(list(R.glob('replay.part*'))))
