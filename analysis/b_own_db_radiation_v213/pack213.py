import pathlib,sys,json,gzip,hashlib,base64
H=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v205'))
from verify import check
P=pathlib.Path('private_inputs/v213_owner');D=H/'results';D.mkdir(exist_ok=True)
v=json.load(gzip.open(P/'results.json.gz','rt'));n=check(v)
# Complete aggregate fits, support failures, and reference contrasts, no raw species IDs.
b=gzip.compress(json.dumps(v,allow_nan=False,separators=(',',':')).encode(),mtime=0)
r=dict(source_run=53157443361,source_artifact=18408484124,integration=json.loads((P/'receipt.json').read_text()),verified_fits=n,sha256=hashlib.sha256(b).hexdigest(),source_archive_sha256=hashlib.sha256(pathlib.Path('private_inputs/v213_sources.zip').read_bytes()).hexdigest())
s=base64.b64encode(b).decode()
for f in D.glob('replay.part*'):f.unlink()
for i in range(0,len(s),125000):(D/f'replay.part{i//125000:02d}').write_text(s[i:i+125000])
(D/'receipt.json').write_text(json.dumps(r,indent=2))
print('verified',n,'encoded bytes',len(s))
