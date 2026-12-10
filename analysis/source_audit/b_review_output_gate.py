#!/usr/bin/env python3
"""Author-local output-only verification. Do not export the private capsule.
The allowlist is the existing committed regional raw/adjusted summary, not a
new disclosure review, public-data licence or complete empirical replay.
"""
import argparse, copy, hashlib, importlib.util, json, os
from pathlib import Path

CAPSULE = '715b72cd12be99ab01f1160a89083edc09904607994e4aac484533994a0137bc'
VERIFIER = '38f4941c57315a93be77e164654f687852103c04e1eb48af32d50a4b820ac3e0'
PRIOR = '95ad98536c9c87421f4139495208f9a79481c7c28899c7eee494c43bd01f6834'
REGIONS = ('northern_high_latitude','northern_midlatitude','southern_extratropical','tropical')

def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def validate_view(view, prior):
    # Exact object equality (not a substring/redaction filter): no arbitrary
    # fields, extra estimates, vector arrays, IDs or changed numbers allowed.
    expected = {'scope':'all_recorded_genus_count_radius_one_n15',
        'units':'percentage points; six decimals',
        'panels':prior['panels'],
        'all_36_private_estimate_interval_sets_verified':True,
        'output_only_not_full_empirical_replay':True,
        'reviewer_access_authorized':False,'rights_cleared':False}
    if json.dumps(view,sort_keys=True,allow_nan=False)!=json.dumps(expected,sort_keys=True,allow_nan=False):
        raise ValueError('output differs from existing allowed regional summaries')
    return True

def run(capsule, baseline, verifier, prior_path, output):
    assert (digest(capsule),digest(verifier),digest(prior_path))==(CAPSULE,VERIFIER,PRIOR)
    prior=json.loads(prior_path.read_bytes());assert prior['all_36_sets_verified'] and not prior['source_rights_cleared'] and not prior['reviewer_access_authorized']
    spec=importlib.util.spec_from_file_location('pinned_verifier',verifier);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    q=mod.verify(json.loads(capsule.read_bytes()),mod.baseline(baseline));assert q['all_36_sets_verified'] and q['cluster_vectors_verified']==36
    # Construct, never redact a copy of the source object.
    panels={}
    for reg in REGIONS:
        p=q['panels'][reg];entry={'support':p['support'],'estimable':p['estimable'],'estimates':{}}
        if p['estimable']:
            entry['estimates']={m:{k:[round(x*100,6) for x in vals] for k,vals in p['estimates'][m].items()} for m in ('raw_gap','adjusted_gap')}
        panels[reg]=entry
    view={'scope':'all_recorded_genus_count_radius_one_n15','units':'percentage points; six decimals','panels':panels,'all_36_private_estimate_interval_sets_verified':True,'output_only_not_full_empirical_replay':True,'reviewer_access_authorized':False,'rights_cleared':False}
    assert validate_view(view,prior)
    trials=[]
    bad=copy.deepcopy(view);bad['cluster_means']=[0.1];trials.append(bad)
    bad=copy.deepcopy(view);bad['panels']['tropical']['source_id']='example';trials.append(bad)
    bad=copy.deepcopy(view);bad['panels']['tropical']['estimates']['adjusted_gap']['block'][0]+=0.001;trials.append(bad)
    bad=copy.deepcopy(view);bad['panels']['tropical']['estimates']['adjusted_gap']['block'].append(0.);trials.append(bad)
    bad=copy.deepcopy(view);bad['reviewer_access_authorized']=True;trials.append(bad)
    bad=copy.deepcopy(view);bad['panels']['northern_high_latitude']['estimates']['raw_gap']={'block':[0.,0.,0.]};trials.append(bad)
    for bad in trials:
        try:validate_view(bad,prior)
        except ValueError:pass
        else:raise AssertionError('unexpected field/value accepted')
    assert not output.exists()
    with output.open('x') as f:json.dump(view,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    return {'private_estimate_interval_sets_verified':36,'existing_regional_summary_sets_emitted':sum(len(v) for p in panels.values() for v in p['estimates'].values()),'existing_summary_exact':True,'negative_output_tests_rejected':len(trials),'output_bytes':output.stat().st_size,'output_sha256':digest(output),'capsule_vectors_exported':False,'raw_archive_opened':False,'new_empirical_fit':False,'reviewer_access_authorized':False,'rights_cleared':False}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('capsule','baseline','verifier','prior','output'):p.add_argument('--'+n,type=Path,required=True)
    a=p.parse_args();os.umask(0o077);assert os.environ.get('GITHUB_ACTIONS','').lower()!='true'
    print(json.dumps(run(a.capsule,a.baseline,a.verifier,a.prior,a.output),sort_keys=True))
