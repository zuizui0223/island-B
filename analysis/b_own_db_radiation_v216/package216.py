from pathlib import Path
import json,gzip,base64,hashlib
p=Path('analysis/b_own_db_radiation_v216'); o=Path('private_inputs/v216_owner');v=json.load(gzip.open(o/'macro216.json.gz')); integ=json.load(open(o/'integration216.json'))
r=json.load(open('private_inputs/v216_gift/receipt.json')); sources=json.load(open('private_inputs/v216_sources/receipt.json')); gift={'lists':len(r),'raw_rows':sum(a['rows'] for a in r),'entities':len({a['geo_entity'] for a in r}),'successful':sum(a['ok'] for a in r),'archive_sha256':hashlib.sha256(Path('private_inputs/v216_gift.zip').read_bytes()).hexdigest(),'run_id':53229465737}
# Replay all primary joint-response models (fixed color+symmetry and flexible
# any-2 axes). Use both gates, all origins & scales, all adjustment sets, all
# carriers; retain every attempted primary model, including failures.
sel={k for k in v['results'] if ('/color_symmetry/' in k or '/floral_any/' in k) and ('/strict_geo/' in k or '/disjoint_geo/' in k or '/guild_flower/' in k) }
# Keep all actual fit outputs/moments in the sealed owner checkpoint; GH replays
# a non-cherry-picked subset of primary families. Further restrict to full &
# light (reduced variants retained in checkpoint), and for primary expansion
# use expanded and broad updated carriers, original named for comparison.
sel={k for k in sel if k.split('/')[0] in ('expanded','broad_updated','named') and k.split('/')[-1] in ('full','light') and k.split('/')[3] in ('within','between')}
rr={k:v['results'][k] for k in sorted(sel)}; mm={k:v['moments'][k] for k in sorted(sel) if k in v['moments']}
receipt={**v['receipt'],'all_fits':v['receipt']['fits'],'all_attempts':v['receipt']['attempts'],'fits':len(mm),'attempts':len(rr),'scope':'All primary strict/disjoint geographic and guild-vs-flower models for fixed color+symmetry or any two axes on named, expanded and broad_updated carriers; all origins, gates, within/between, full/light. No selection by result.'}
out={'receipt':receipt,'integration':integ,'gift_status':gift,'sources':sources,'results':rr,'moments':mm,'coverage':{k:v['coverage'][k] for k in rr}}
raw=gzip.compress(json.dumps(out,separators=(',',':'),allow_nan=False).encode(),mtime=0)
for f in p.joinpath('results').glob('replay.part*'):f.unlink()
for i,j in enumerate(range(0,len(raw),48000)):p.joinpath('results',f'replay.part{i:03}').write_bytes(base64.b64encode(raw[j:j+48000]))
meta={'receipt':receipt,'integration':integ,'gift_status':gift,'sources':sources,'replay_sha256':hashlib.sha256(raw).hexdigest()}
p.joinpath('results','receipt.json').write_text(json.dumps(meta,indent=2));print(json.dumps(receipt,indent=2));print('replay bytes',len(raw),'parts',len(list(p.joinpath('results').glob('replay.part*'))))
