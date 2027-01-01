"""Select replay by trait source, support panel, and model, never significance."""
import json,gzip,pathlib
from floral import O
p=pathlib.Path(__file__).parent/'results';p.mkdir(exist_ok=True)
r={};v={};receipt={}
for n in ('floral','measured','color'):
 d=json.load(gzip.open(O/(n+'_results.json.gz'),'rt'))
 receipt[n]={'attempts':len(d['results']),'fits':len(d['moments'])}
 if n=='floral':receipt.update(coverage=d['coverage'],version_diff=d['version_diff'],fit_support=d['support'])
 if n=='measured':receipt['measured_support']=d['coverage']
 if n=='color':receipt['color_support']=d['coverage']
 for k,m in d['moments'].items():
  f=k.split('/');take=False
  if n=='floral':
   take=(f[0].startswith('db12_') and ((f[1]=='strict' and f[2] in ('geo','continuous_af','categorical_af','within_genus')) or (f[1] in ('m1','m2','m3') and f[2]=='anchor' and f[3] in ('fd','continuous_af','categorical_af') and f[-1]=='guild_change_anchor')))
  elif n=='measured':take=True
  elif n=='color':take=True
  if take:r[n+'/'+k]=d['results'][k];v[n+'/'+k]=m
receipt['github_replay_fits']=len(v);receipt['full_fitted']=sum(receipt[n]['fits'] for n in ('floral','measured','color'))
# Only selected support summaries public (no individual taxa or island IDs).
receipt['fit_support']={k:w for k,w in receipt['fit_support'].items() if k in [a.rsplit('/',1)[0].removeprefix('floral/') for a in r]}
(p/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
(p/'primary_replay.json.gz').write_bytes(gzip.compress(json.dumps(dict(results=r,moments=v),separators=(',',':'),allow_nan=False).encode(),mtime=0))
print('Selected',len(v),'full',receipt['full_fitted'])
