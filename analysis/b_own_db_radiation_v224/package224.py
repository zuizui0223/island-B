from pathlib import Path
import gzip,json,base64,hashlib
import pandas as pd,numpy as np
O=Path('private_inputs/v224_owner');H=Path(__file__).resolve().parent
r=json.load(gzip.open(O/'result224.json.gz'));s=json.load(gzip.open(O/'study_result224.json.gz'));f=json.load(gzip.open(O/'range_result224.json.gz'))
ks=[k for k in r['moments'] if (k.startswith('all/') and '/both2/' in k and k.endswith('/full') and any('/'+x+'/' in k for x in ['decomposition','weighted','identity','BM','OU10','flower'])) or (k.startswith('consensus/') and k.endswith('/reduced') and any('/'+x+'/' in k for x in ['decomposition','BM','OU10']))]
v={'receipt':r['receipt'],'fits':len(r['moments'])+len(s['moments'])+len(f['moments']),'attempts':len(r['models'])+len(s['models'])+len(f['models']),'summaries':r['summaries'],'study':{'receipt':s['receipt'],'summaries':s['summaries']},'range':{'receipt':f['receipt'],'summaries':f['summaries']},'models':{k:r['models'][k] for k in ks}|{'study/'+k:s['models'][k] for k in s['moments']},'moments':{k:r['moments'][k] for k in ks}|{'study/'+k:s['moments'][k] for k in s['moments']},'public_sources':{'regional_run':53251462992,'range_failed':53251933441,'range_success':53252013061}}
# Only anonymous sums of archipelago-level means; never release small-cell labels.
d=pd.read_csv(O/'pairs224.csv.gz');st=pd.read_csv(O/'study224.csv.gz')
des={}
def describe(tag,z,ys,target):
 z=z.dropna(subset=ys)
 if z.empty:return
 w=z.groupby(['block','genus','pair','i','j'],as_index=False)[ys].mean();u=w.groupby(['block','pair'])[ys].mean().groupby('block').mean()
 des[tag]={}
 for y in ys:
  x=u[y].to_numpy();des[tag][y]={'n':len(x),'sum':float(x.sum()),'sum2':float(np.dot(x,x)),'positive':int((x>0).sum()),'target':target['values'][y]}
for o,z in [('all',d),('consensus',d[d.consensus])]:
 for sc,q in [('within',z[~z.between]),('between',z[z.between])]:
  k=f'{o}/{sc}/both2';ys=['guild','null_guild','excess','weighted_excess','identity','null_identity','identity_excess']
  describe(k,q[q.min_degree.ge(2)],ys,r['summaries'][k]['summary'])
describe('study/all',st,['guild','null_guild','excess','conditional_null','conditional_excess'],s['summaries']['all']['summary'])
v['descriptive_moments']=des
raw=gzip.compress(json.dumps(v,separators=(',',':'),allow_nan=False).encode(),mtime=0)
R=H/'results';R.mkdir(exist_ok=True)
for a in R.glob('replay.part*'):a.unlink()
for i,j in enumerate(range(0,len(raw),45000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+45000]))
(R/'receipt.json').write_text(json.dumps({k:v[k] for k in ['receipt','fits','attempts','public_sources']}|{'study':s['receipt'],'range':f['receipt'],'replay_models':list(v['moments']),'descriptive_panels':list(des),'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
print('replay models',len(v['moments']),'descriptive panels',len(des),'chunks',len(list(R.glob('replay.part*'))))
