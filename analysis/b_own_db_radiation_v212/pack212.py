"""Keep owner joins private, replay independently computed aggregate moments.
Selection by fixed panels only, retain failed support checks. No species identifiers."""
import pathlib,sys,json,gzip,hashlib,base64
H=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v205'))
from verify import check
P=pathlib.Path('private_inputs/v212_owner');D=H/'results';D.mkdir(exist_ok=True)
V={'matched':json.load(gzip.open(P/'results.json.gz','rt')),'floral':json.load(gzip.open(P/'floral_results.json.gz','rt')),'slopes':json.load(gzip.open(P/'slopes_results.json.gz','rt')),'direct_relative':json.load(gzip.open(P/'direct_relative_results.json.gz','rt'))}
full={k:check(v) for k,v in V.items()}
def pick(kind,k):
 s=k.split('/')
 if kind=='direct_relative':return True
 if kind=='slopes':return s[1] in ['original_auto5','expanded_bag_cross5']
 if kind=='matched':
  if k.startswith('fixed_climate/'):return ('expanded_bag_cross5' in s or 'original_auto5' in s or 'raz_bag_cross5' in s or s[-1]=='geo')
  if k.startswith('same_survey/'):return True
  return s[1] in ['m1','m2','m3'] and s[2]=='expanded' and s[3]=='climate_common' and (s[-1] in ['geo','reduced'] or 'expanded_bag_cross5' in s)
 return any(a in s[0] for a in ['tube_depth','flower_size','primary_color','symmetry']) and s[2]=='log_strict' and (s[-1]=='base' or 'expanded_bag_cross5' in s or 'raz_bag_cross5' in s or 'original_auto5' in s)
A={}
for kind,w in V.items():
 ks=[k for k in w['results'] if pick(kind,k)]
 A[kind]={**{k:w[k] for k in ['coverage','trait_species','named_edges','survey_local_edges','climate_counts'] if k in w},'results':{k:w['results'][k] for k in ks},'support':{k:w['support'][k] for k in ks},'moments':{k:w['moments'][k] for k in ks if k in w['moments']}}
 if 'slopes' in w:A[kind]['slopes']={k:w['slopes'][k] for k in ks if k in w['slopes']}
replay={k:check(v) for k,v in A.items()}
r=dict(source_run=53149211076,source_artifact=18405536643,integration=json.loads((P/'integration_receipt.json').read_text()),full_local_fits=full,github_selected_fits=replay,source_archive_sha256=hashlib.sha256(pathlib.Path('private_inputs/v212_sources.zip').read_bytes()).hexdigest())
b=gzip.compress(json.dumps(A,allow_nan=False,separators=(',',':')).encode(),mtime=0);r['sha256']=hashlib.sha256(b).hexdigest()
s=base64.b64encode(b).decode()
for f in D.glob('replay.part*'):f.unlink()
for i in range(0,len(s),125000):(D/f'replay.part{i//125000:02d}').write_text(s[i:i+125000])
(D/'receipt.json').write_text(json.dumps(r,indent=2))
print('verified locally',full,'selected replay',replay,'text bytes',len(s),flush=True)
