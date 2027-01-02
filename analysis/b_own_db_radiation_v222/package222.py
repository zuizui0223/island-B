from pathlib import Path
import gzip,json,base64,hashlib
O=Path('private_inputs/v222_owner');H=Path(__file__).resolve().parent
r=json.load(gzip.open(O/'result222.json.gz'))
ks=[k for k in r['moments'] if (k.startswith('expanded/all/') and ('/both2/' in k or k.endswith('/all/flower'))) or (k.startswith('expanded/oceanic_noNC/') and k.endswith('/light')) or k.startswith('geo/GBOTB/500/')]
v={'receipt':r['receipt'],'fits':len(r['moments']),'attempts':len(r['models']),'summaries':r['summaries'],'models':{k:r['models'][k] for k in ks},'moments':{k:r['moments'][k] for k in ks},'public_sources':{'first_run':53248900694,'retry_run':53249477807,'raw_globi_nonempty':6980,'epmc_searches':9}}
raw=gzip.compress(json.dumps(v,separators=(',',':'),allow_nan=False).encode(),mtime=0)
R=H/'results';R.mkdir(exist_ok=True)
for f in R.glob('replay.part*'):f.unlink()
for i,j in enumerate(range(0,len(raw),45000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+45000]))
(R/'receipt.json').write_text(json.dumps({k:v[k] for k in ['receipt','fits','attempts','public_sources']}|{'replay_models':ks,'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
print('replay models',len(ks),'chunks',len(list(R.glob('replay.part*'))))
