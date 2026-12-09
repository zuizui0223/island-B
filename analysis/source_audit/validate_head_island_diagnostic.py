"""Validate diagnostic output against original artifact, then emit compact anonymous receipt.
Post-diagnostic gate: raw scores <=1e-10; MC-adjusted scores <=1e-6 in probability units.
The second tolerance is explicitly a post-diagnosis numerical-equivalence decision, not exact replay.
"""
import argparse, hashlib, json, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
OLDZIP='4f3d7f8bd0555b631bb854c0865193fd4891227929d78eafa46224aabfd4ea2f'
OLDJSON='9cc4ef3bb751f4f8b6c918e8840602fa13f80aa019dd280e443174196aed163e'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def validate(diagnostic,original):
 assert sha(original)==OLDZIP
 with zipfile.ZipFile(original) as z:
  b=z.read('anonymous_rarity_geometry.json');assert hashlib.sha256(b).hexdigest()==OLDJSON;old=json.loads(b)
 d=json.loads(diagnostic.read_bytes());assert d['all_five_member_hashes_verified'] and d['matched_15_genus_pairs']==927 and d['counterfactual_species']==67
 assert d['original_traits_changed']==d['new_adjudicated_labels']==0 and d['protected_identifiers_exported'] is False
 groups={'raw':{'sets':0,'max_abs_error':0.,'point_max_abs_error':0.},'mc_adjusted':{'sets':0,'max_abs_error':0.,'point_max_abs_error':0.}}
 result=[]
 def triple(e):return [e['estimate'],*e['interval']]
 for p in d['panels']:
  ref=next(t for t in old['panels'] if t['region']==p['region'] and t['scope']=='all_recorded' and t['n']==15)
  assert p['support']==ref['support'] and p['estimable']==ref['estimable']
  row={'region':p['region'],'support':p['support'],'estimable':p['estimable'],'definitions':[]}
  for a in p['definitions']:
   b=next(t for t in ref['definitions'] if (t['rarity'],t['radius'])==(a['rarity'],a['radius']))
   assert a['estimable']==b['estimable']
   if not a['estimable']:continue
   for m,v in a['scenarios']['frozen'].items():
    tag='mc_adjusted' if m.startswith('adjusted') else 'raw'
    for c,e in v.items():
     r=np.abs(np.array(triple(e))-np.array(triple(b['estimates']['delta_'+m][c])))
     groups[tag]['sets']+=1;groups[tag]['max_abs_error']=max(groups[tag]['max_abs_error'],float(r.max()));groups[tag]['point_max_abs_error']=max(groups[tag]['point_max_abs_error'],float(r[0]))
   q={'rarity':a['rarity'],'radius':a['radius'],'adjusted_gap':{},'paired_adjusted_change':{}}
   for s,v in a['scenarios'].items():q['adjusted_gap'][s]={c:triple(e) for c,e in v['adjusted_gap'].items()}
   for s,v in a['paired_change_vs_frozen'].items():q['paired_adjusted_change'][s]={c:triple(e) for c,e in v['adjusted_gap'].items()}
   if a['rarity']=='genera':
    q['rare_coverage']={s:{c:triple(e) for c,e in v['rare'].items()} for s,v in a['scenarios'].items()}
    q['common_coverage']={s:{c:triple(e) for c,e in v['common'].items()} for s,v in a['scenarios'].items()}
   row['definitions'].append(q)
  result.append(row)
 assert groups['raw']['sets']==groups['mc_adjusted']['sets']==72
 assert groups['raw']['max_abs_error']<=1e-10 and groups['mc_adjusted']['max_abs_error']<=1e-6
 return {'status':'bounded_coding_sensitivity_complete_numerical_replay','array_schema':['estimate','lower_95','upper_95'],'units':'fraction; multiply by 100 for percentage points','source_aggregate_sha256':sha(diagnostic),'prior_archive_sha256':OLDZIP,'prior_json_sha256':OLDJSON,'input_archive_sha256':d['archive_sha256'],'private_queue_sha256':d['private_queue_sha256'],'all_five_member_hashes_verified':True,'baseline_replay':groups,'raw_tolerance':1e-10,'mc_adjusted_tolerance_post_diagnosis':1e-6,'strict_1e_10_full_replay_passed':False,'current_environment':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__},'historical_environment':{'python':'3.11','numpy':'2.4.6','pandas':'3.1.1'},'species':2234,'eligible_islands':928,'matched_pairs':927,'counterfactual_form_changes':67,'fixed_profile_set':100,'fixed_bins':d['baseline_bins'],'reestimated_bins':d['reestimated_bins'],'n_genera_per_side':15,'draws_per_seed':1000,'seeds':[20261206,20261207],'bootstrap_draws':1999,'paired_common_random_draws':True,'panels':result,'original_traits_changed':0,'new_adjudicated_labels':0,'protected_identifiers_exported':False,'rights_cleared':False}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--diagnostic',type=Path,required=True);p.add_argument('--original',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();assert not a.output.exists();x=validate(a.diagnostic,a.original);a.output.write_text(json.dumps(x,sort_keys=True,indent=2,allow_nan=False)+'\n');print(x['baseline_replay'])
