"""Compact primary replay for GitHub; full fitted aggregate audit kept privately.
Rules are fixed by source, support panel and model specification, not p-value."""
import json,gzip,pathlib
from assurance import O
p=pathlib.Path(__file__).parent/'results';p.mkdir(exist_ok=True)
r={};v={};receipt={}
for n in ('assurance','anchor','common','robust'):
 d=json.load(gzip.open(O/(n+'_results.json.gz'),'rt'))
 receipt[n]={'attempts':len(d['results']),'fits':len(d['moments'])}
 if n=='assurance':
  receipt['coverage']=d['coverage'];receipt['pair_support']=d['pair_support'];receipt['strata']=d['strata']
 if n=='common':receipt['overlap']=d['overlap']
 if n=='robust':receipt['regional_sensitivity']=d['support']
 if n=='anchor':receipt['directional_support']=d['support']
 for k,m in d['moments'].items():
  f=k.split('/');take=False
  if n=='assurance':
   take=f[0] in ('m2','m3') and f[1] in ('candidate_auto','autofertility','combined_bag_cross','pollen_deficit') and f[2] in ('native','observed','focal') and f[3]=='anchor' and f[4] in ('fd','terrain')
  elif n=='anchor':
   take=f[0] in ('m2','m3') and f[1] in ('candidate_auto','autofertility','combined_bag_cross') and f[2]=='main'
  elif n=='common':
   take=f[0] in ('candidate_auto__autofertility','candidate_auto__combined_bag_cross') and f[1]=='native' and f[2] in ('m2','m3') and f[3]=='anchor'
  elif n=='robust':
   take=f[0] in ('candidate_auto__autofertility','candidate_auto__combined_bag_cross') and f[1]=='m3' and f[3]=='FD' and f[-1]=='guild_change_anchor'
  if take:r[n+'/'+k]=d['results'][k];v[n+'/'+k]=m
receipt['experiment']=json.loads((O/'db2_experiment_receipt.json').read_text())
receipt['github_replay_fits']=len(v);receipt['full_fitted']=sum(receipt[n]['fits'] for n in ('assurance','anchor','common','robust'))
# Checkpoints with full normal equations also support all fits; no owner rows sent.
(p/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
(p/'primary_replay.json.gz').write_bytes(gzip.compress(json.dumps(dict(results=r,moments=v),separators=(',',':'),allow_nan=False).encode(),mtime=0))
print('Selected',len(v),'full',receipt['full_fitted'])
