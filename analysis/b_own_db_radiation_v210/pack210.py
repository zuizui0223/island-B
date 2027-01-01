"""Owner-side check all fits, publish outcome-blind prespecified main panel and
cross-axis/leaveout sufficient statistics only; no raw species rows."""
import pathlib,sys,json,gzip,hashlib,base64
H=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v205'))
from verify import check
P=pathlib.Path('private_inputs/v210_owner');D=H/'results';D.mkdir(exist_ok=True)
macro=json.load(gzip.open(P/'macro_results.json.gz','rt'));direct=json.load(gzip.open(P/'direct/results.json.gz','rt'))
allfit={'macro':check(macro),'direct':check(direct)}
primaryaxes={'db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class'}
def keepmacro(k):
 t=k.split('/')
 # All five prespecified DB2 axes, standard all-origin/oceanic, both and
 # separate within/between, main and AF; common axis pairs and leaveout.
 if t[0]=='leaveout':return True
 if t[0]=='common':return t[1]=='standard' and t[2] in ['all','oceanic'] and t[3]=='both'
 return len(t)==6 and t[0]=='standard' and t[1] in ['all','oceanic'] and t[2]=='distinct' and t[4] in primaryaxes and t[5] in ['geo','af_common_base','af_context','focal_assurance','matched_geo']
def keepdirect(k):
 t=k.split('/')
 return len(t)==6 and t[0]=='m2' and t[1] in ['all','oceanic'] and t[2] in ['named','expanded'] and t[3] in ['distinct','strict'] and t[5] in ['simple','adjusted','geo','assurance','matched_named']
# Support rows for common axes not always identical keys; keep all aggregate
# support counts (not species identities) for audit.
def trim(x,pred):
 k={k for k in x['results'] if pred(k)}
 return {**{a:b for a,b in x.items() if a not in ['results','moments']},'results':{a:x['results'][a] for a in sorted(k)},'moments':{a:x['moments'][a] for a in sorted(k) if a in x['moments']}}
m=trim(macro,keepmacro);d=trim(direct,keepdirect)
replay={'macro':m,'direct':d};counts={'macro':check(m),'direct':check(d)}
b=gzip.compress(json.dumps(replay,separators=(',',':'),allow_nan=False).encode(),mtime=0);s=base64.b64encode(b).decode()
for f in D.glob('replay.part*'):f.unlink()
for i in range(0,len(s),100000):(D/f'replay.part{i//100000:02d}').write_text(s[i:i+100000])
rec={'full_local_fits':allfit,'github_selected_fits':counts,'sha256':hashlib.sha256(b).hexdigest(),'source_run':53141641737,'integration':json.load(open(P/'integration_receipt.json')),'source_field_download_receipt':json.load(open(P.parent/'v210_field/receipt.json'))}
(D/'receipt.json').write_text(json.dumps(rec,indent=2));print('verified locally',allfit,'selected',counts,'bytes',len(b),flush=True)
