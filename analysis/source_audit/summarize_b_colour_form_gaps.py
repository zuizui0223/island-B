"""Aggregate the exact no-pointer colour/form cohort and bounded current-source review.
The owner-local input is prepared from the hash-verified frozen source archive;
never publish species rows or the local observation table. No value changes.
"""
import argparse, collections, hashlib, json
from pathlib import Path

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def audit(queue, obs):
 rows=json.loads(queue.read_bytes()); observations=json.loads(obs.read_bytes())
 B={(r['species'],r['trait']):r for r in rows}
 assert len(B)==len(rows)==175
 traits=('flower_primary_color','floral_form'); report={}; trans=collections.Counter()
 for t in traits:
  d=[r for r in rows if r['trait']==t];c=collections.Counter()
  for r in d:
   v={a['value'] for a in r['later_records']}
   if not v:c['no_later_key']+=1
   elif any(r['state'] in a.split('|') for a in v):
    assert all(a!=r['state'] for a in v)
    c['multistate_contains_frozen']+=1
   else:c['different_state']+=1
   a=[x['value'] for x in r['later_records'] if x['representation'].startswith('trait-source/')]
   assert len(a)<=1
   if t=='floral_form':trans[(r['state'],a[0] if a else '(missing)')]+=1
  report[t]={'total':len(d),**{k:c[k] for k in ('no_later_key','multistate_contains_frozen','different_state')}}
 assert report=={'flower_primary_color':{'total':43,'no_later_key':0,'multistate_contains_frozen':40,'different_state':3},'floral_form':{'total':132,'no_later_key':8,'multistate_contains_frozen':0,'different_state':124}}
 head={a:n for (a,b),n in trans.items() if b=='composite_head'};assert head=={'other_described':51,'tubular':16}
 seen=set();dispositions=collections.Counter();reviewed=collections.Counter()
 for x in observations:
  k=(x['species'],x['trait']);assert k in B and k not in seen and x['url'].startswith('https://') and x['observation'] and x['source']
  seen.add(k);reviewed[k[1]]+=1;dispositions[x['disposition']]+=1
 assert len(seen)==8 and len({s for s,t in seen})==8 and reviewed==dict.fromkeys(traits,4)
 return {'cohort':report,'form_transition_counts':[{'frozen':a,'later_atomic':b,'cells':n} for (a,b),n in sorted(trans.items())], 'later_composite_head':sum(head.values()),'later_composite_head_by_frozen':head,'reviewed_current_source_cells':len(seen),'reviewed_by_trait':dict(reviewed),'current_source_dispositions':dict(dispositions),'current_review_representative':False,'new_original_selected_lineage_certified':0,'new_redistribution_permission_certified':0,'new_trait_labels':0,'new_biological_fits':0,'private_queue_sha256':sha(queue),'private_observation_receipt_sha256':sha(obs),'protected_identifiers_exported':False}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--queue',type=Path,required=True);p.add_argument('--observations',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=audit(a.queue,a.observations);a.output.write_text(json.dumps(r,sort_keys=True,indent=2)+'\n');print(json.dumps(r,sort_keys=True))
