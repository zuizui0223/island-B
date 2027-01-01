"""Publish aggregate sufficient statistics and check all owner fits locally.
Selection is based on analysis panels, not p-values; keep insufficient fits."""
import pathlib,sys,json,gzip,hashlib,base64
import pandas as pd
H=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v205'))
from verify import check
P=pathlib.Path('private_inputs/v211_owner');D=H/'results';D.mkdir(exist_ok=True)
V={k:json.load(gzip.open(P/f'{k}_results.json.gz','rt')) for k in ['lineage','geometry']}
V['direct']=json.load(gzip.open(P/'direct/results.json.gz','rt'))
allfit={k:check(v) for k,v in V.items()}
def pick(k,t):
 s=t.split('/')
 if k=='lineage':
  return s[0]=='standard' and s[1] in ['climate_res','db12_flower_primary_color','db12_tube_depth_class','db12_floral_symmetry'] and s[2]=='native' and s[3] in ['all','oceanic','oceanic_volcanic'] and s[4] in ['log_endemic','log_strict'] and s[5] in ['geo','af']
 if k=='geometry':
  return s[0] in ['oceanic','oceanic_volcanic'] and s[1]=='log_strict'
 return len(s)==6 and s[0]=='m2' and s[1] in ['all','oceanic'] and s[2] in ['named','expanded'] and s[3] in ['distinct','strict'] and s[5] in ['geo','assurance','matched_named']
def trim(k,v):
 a={s for s in v['results'] if pick(k,s)}
 # keep aggregate inclusion counts and coefficients only; exclude source-local names
 return {**{x:v[x] for x in ['support','coverage','geology','availability_formula','fixed_groups','matched_updated_groups','counts'] if x in v},'results':{s:v['results'][s] for s in sorted(a)},'moments':{s:v['moments'][s] for s in sorted(a) if s in v['moments']}}
v={k:trim(k,w) for k,w in V.items()};selected={k:check(w) for k,w in v.items()}
q=pd.read_csv(P/'direct/pairs_m2.csv.gz',low_memory=False);q=q[~q.conspecific&q.guild_expanded.notna()];a=q[q.origin.eq('oceanic')];s=a[a.strict&a.between.eq(1)]
receipt=dict(full_local_fits=allfit,github_selected_fits=selected,source_run=53144303092,source_artifact=18403407510,integration=json.loads((P/'integration_receipt.json').read_text()),direct_support=dict(all=len(q),oceanic=len(a),oceanic_strict_cross=len(s),archipelagos=q.block.nunique(),oceanic_archipelagos=a.block.nunique()),fixed_macro_pairs=65648)
b=gzip.compress(json.dumps(v,allow_nan=False,separators=(',',':')).encode(),mtime=0);receipt['sha256']=hashlib.sha256(b).hexdigest()
s=base64.b64encode(b).decode();print('fits',allfit,selected,'bytes',len(s),flush=True)
for f in D.glob('replay.part*'):f.unlink()
for i in range(0,len(s),170000):(D/f'replay.part{i//170000:02d}').write_text(s[i:i+170000])
(D/'receipt.json').write_text(json.dumps(receipt,indent=2))
