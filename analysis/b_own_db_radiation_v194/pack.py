import argparse,base64,gzip,json,pathlib
a=argparse.ArgumentParser();a.add_argument('--private-results',type=pathlib.Path,required=True);v=a.parse_args()
out=pathlib.Path(__file__).parent/'results'
original=v.private_results/'full_dual_replay.json.gz'
if original.exists():payload=json.loads(gzip.decompress(original.read_bytes()))
else:payload=json.loads(gzip.decompress(base64.b64decode(''.join(p.read_text() for p in sorted(out.glob('replay.part*.txt'))))))
bridge=json.loads((v.private_results/'bridge.json').read_text())
# Outcome-independent selection by analysis family, both thresholds/specifications.
# Remaining fits stay in the all-model summary, with full moments owner-side.
m={k:q for k,q in payload['macro_moments'].items() if k.endswith('/joint') or k.endswith('/sharing') or k.endswith('/conditional') or k.startswith(('potential/','direct/'))}
b={k:q for k,q in bridge['moments'].items() if k.endswith('/joint')}
x=dict(result=payload['result'],macro_moments=m,pair_moments=payload['pair_moments'],bridge_result=bridge['result'],bridge_moments=b,bridge_contrasts=bridge['contrasts'],
       full_macro_fits=len(payload['macro_moments']),full_bridge_fits=len(bridge['moments']))
dump=lambda x:json.dumps(x,allow_nan=False,separators=(',',':')).encode()
raw=gzip.compress(dump(x),mtime=0)
(v.private_results/'full_dual_replay.json.gz').write_bytes(gzip.compress(dump(payload),mtime=0))
for p in out.glob('replay.part*.txt'):p.unlink()
for p in out.glob('compact*.gzpart'):p.unlink()
for i in range(0,len(raw),160000):(out/f'compact{i//160000:02d}.gzpart').write_bytes(raw[i:i+160000])
print(len(raw),'bytes',len(m),'macro',len(b),'bridge',len(payload['pair_moments']),'pair')
