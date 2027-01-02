from pathlib import Path
import gzip,json,base64,hashlib
O=Path('private_inputs/v230_owner');H=Path(__file__).resolve().parent;r=json.load(gzip.open(O/'result230.json.gz'))
sel=[]
for k in r['moments']:
 if k.startswith(('pooled/body/','pooled/body_wing/')) and '/near20/' in k and '/degree2/' in k and k.endswith(('/endemic','/endemic_full','/endemic_within_arch','/tree2')):sel.append(k)
 if k.startswith(('pooled/body/','pooled/body_wing/','pooled/bee_itd/')) and '/congener/' in k and '/degree2/' in k and k.endswith('/endemic_reduced'):sel.append(k)
 if k.startswith('null_decomp/') and ('body_wing' in k or '/body/' in k) and ('/degree2/' in k or '/oceanic/' in k):sel.append(k)
 if k.startswith('scale/pooled/body') and '/near20' in k:sel.append(k)
 if k.startswith('move_near20/pooled/') and '/degree2/mean_move/' in k and ('/within_excess/False' in k or '/geo_status/False' in k):sel.append(k)
des={};summ={}
for k,v in r['descriptive_moments'].items():
 if not all(x['n']>=3 for x in v.values()):continue
 if k.startswith('matched_between/pooled/') and '/degree2/distinct/' in k and any('/'+a+'/' in k for a in ['body','body_wing','mouth','direct_move_typical','direct_move_max','bee_itd']):des[k]=v;summ[k]=r['summaries'][k]
v={'receipt':r['receipt'],'fits':len(r['moments']),'attempts':len(r['models']),'summaries':summ,'models':{k:r['models'][k] for k in sel},'moments':{k:r['moments'][k] for k in sel},'descriptive_moments':des}
raw=gzip.compress(json.dumps(v,allow_nan=False,separators=(',',':')).encode(),mtime=0);R=H/'results';R.mkdir(exist_ok=True)
for a in R.glob('replay.part*'):a.unlink()
for i,j in enumerate(range(0,len(raw),24000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+24000]))
(R/'receipt.json').write_text(json.dumps({'receipt':v['receipt'],'fits':v['fits'],'attempts':v['attempts'],'replay_models':sel,'descriptive_panels':list(des),'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
print('replay models',len(sel),'descriptive panels',len(des),'chunks',len(list(R.glob('replay.part*'))))
