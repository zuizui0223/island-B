from pathlib import Path
import gzip,json,base64,hashlib
O=Path('private_inputs/v228_owner');H=Path(__file__).resolve().parent
r=json.load(gzip.open(O/'result228.json.gz'));sel=[]
for k in r['moments']:
 if k.startswith(('pooled/GBOTB/near20/oceanic/','pooled/GBOTB/congener/oceanic/')) and '/degree2/' in k and k.endswith(('/reduced','/within_arch','/opportunity','/flower','/absolute')):sel.append(k)
 if k.startswith('pooled/GBMB/near20/oceanic/') and '/degree2/' in k and k.endswith(('/reduced','/within_arch')):sel.append(k)
 if k.startswith(('named/GBOTB/near20/all/','pooled/GBOTB/near20/all/','pooled/GBOTB/congener/all/')) and '/degree2/BM/' in k and k.endswith(('/reduced','/within_arch','/opportunity','/flower')):sel.append(k)
 if k.startswith(('age_adjust/pooled/GBOTB/near20/oceanic/','scale/pooled/GBOTB/near20/oceanic/')) and '/degree2/' in k:sel.append(k)
 if k.startswith('pooled/GBOTB/near20/oceanic/') and '/degree1/BM/' in k and k.endswith('/reduced'):sel.append(k)
des={};summ={}
for k,v in r['descriptive_moments'].items():
 if not all(s['n']>=3 for s in v.values()):continue
 if '/GBOTB/' not in k or '/degree2/' not in k or '/near20/' not in k:continue
 des[k]=v;summ[k]=r['summaries'][k]
# Anonymous moments only; no species, island IDs, source identifiers or coordinates.
v={'receipt':r['receipt'],'fits':len(r['moments']),'attempts':len(r['models']),'summaries':summ,'models':{k:r['models'][k] for k in sel},'moments':{k:r['moments'][k] for k in sel},'descriptive_moments':des}
raw=gzip.compress(json.dumps(v,allow_nan=False,separators=(',',':')).encode(),mtime=0);R=H/'results';R.mkdir(exist_ok=True)
for a in R.glob('replay.part*'):a.unlink()
for i,j in enumerate(range(0,len(raw),24000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+24000]))
(R/'receipt.json').write_text(json.dumps({'receipt':v['receipt'],'fits':v['fits'],'attempts':v['attempts'],'replay_models':sel,'descriptive_panels':list(des),'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
print('replay models',len(sel),'descriptive panels',len(des),'chunks',len(list(R.glob('replay.part*'))))
