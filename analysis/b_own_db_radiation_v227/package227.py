from pathlib import Path
import gzip,json,base64,hashlib
O=Path('private_inputs/v227_owner');H=Path(__file__).resolve().parent
r=json.load(gzip.open(O/'result227.json.gz'));selected=[]
for k in r['moments']:
 if k.startswith('rates/') and '/expanded/flora/GBOTB/1000/' in k and '/complete/BM/' in k and k.endswith(('/reduced','/within_arch')):selected.append(k)
 if k.startswith('rates/pooled/raz/flora/GBOTB/1000/') and '/complete/BM/' in k and k.endswith('/reduced'):selected.append(k)
 if k.startswith('rates/pooled/expanded/flora/GBMB/1000/island/flower/consensus/complete/BM/') and k.endswith('/within_arch'):selected.append(k)
 if k.startswith('focal/') and '/expanded/' in k and k.endswith(('/degree_reduced','/backup_reduced','/backup_within_arch')):selected.append(k)
 if k.startswith('assay/') and '/fruit/' in k and k.endswith(('/af_reduced','/network_only_reduced','/reduced')):selected.append(k)
 if k.startswith('pair/congener/expanded/') and k.endswith('/reduced'):selected.append(k)
 if k.startswith('scale/') and ('/common_arch/' in k or '/common_genus/' in k): selected.append(k)
 if k.startswith('pair/congener/raz/all/') and k.endswith('/idtv_comp/reduced'):selected.append(k)
 if k.startswith('rates/') and '/expanded/network/GBOTB/1000/island/climate/all/complete/BM/reduced' in k:selected.append(k)
 if k.startswith('rates/pooled/expanded/flora/GBOTB/') and '/island/climate/' in k and '/complete/' in k and k.endswith(('/full','/reduced')) and ('/OU10/reduced' in k or '/500/' in k):selected.append(k)
 if k.startswith('rates/pooled/expanded/flora/GBMB/1000/island/climate/') and '/complete/' in k and k.endswith('/reduced'):selected.append(k)
des={};summ={}
for k,v in r['descriptive_moments'].items():
 if not all(s['n']>=3 for s in v.values()):continue
 if k.startswith('rates/') and not ('/expanded/flora/GBOTB/1000/' in k and '/complete/BM' in k):continue
 if k.startswith('focal/') and '/expanded/' not in k and '/raz/' not in k:continue
 if k.startswith('pair/') and '/expanded/' not in k:continue
 des[k]=v;summ[k]=r['summaries'][k]
v={'receipt':r['receipt'],'fits':len(r['moments']),'attempts':len(r['models']),'summaries':summ,'models':{k:r['models'][k] for k in selected},'moments':{k:r['moments'][k] for k in selected},'descriptive_moments':des}
raw=gzip.compress(json.dumps(v,allow_nan=False,separators=(',',':')).encode(),mtime=0);R=H/'results';R.mkdir(exist_ok=True)
for a in R.glob('replay.part*'):a.unlink()
for i,j in enumerate(range(0,len(raw),45000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+45000]))
(R/'receipt.json').write_text(json.dumps({'receipt':v['receipt'],'fits':v['fits'],'attempts':v['attempts'],'replay_models':selected,'descriptive_panels':list(des),'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
print('replay models',len(selected),'descriptive panels',len(des),'chunks',len(list(R.glob('replay.part*'))))
