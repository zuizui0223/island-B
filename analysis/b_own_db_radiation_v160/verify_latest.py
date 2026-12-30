"""Replay anonymous v160.1 2026 dated-tree sufficient stats and matched support."""
import argparse, numpy as np
import rates as r
import importlib.util, pathlib
spec=importlib.util.spec_from_file_location("verify160",pathlib.Path(__file__).with_name("verify.py"))
v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
prev,likelihood=v.prev,v.likelihood
from latest import TREE
def main(a):
    d=prev.prev.read(a.results)
    assert d['tree_receipt']['selected'][0]['tree_sha256']==TREE
    assert d['tree_taxonomy']['tips']==128270
    assert d['tree_taxonomy']['root_tip_range_Ma']<.001
    ref=d['reference_coverage_2026'];shared=d['reference_coverage_shared']
    for key in ref:
        assert ref[key]['rows']==shared[key]['rows']
        assert 0<=shared[key]['tree_matched']<=ref[key]['tree_matched']<=ref[key]['rows']
    assert ref['endemic']['unique_species']==618 and ref['endemic']['rows']==622
    assert len(d['panels'])==6
    c={'moments':0,'slopes':0};n=0
    for p in d['panels']:
        for k in ('model','count_conditioned_sensitivity','historical_no_LGM'):
            prev.check(p.get(k),r.v.GROUPS,c)
        for b in p['biotic']:
            name=b['relation']
            assert b['baseline']['support']==b['extended']['support']
            prev.check(b['baseline'],r.v.GROUPS,c)
            prev.check(b['extended'],{**r.v.GROUPS,name+'_observed':['observed_'+name]},c)
        for q in p['profiles'].values():
            assert q['n_units']==p['model']['support']['rows']
            ll=[likelihood(x) for x in q['common_alpha_profile']];n+=len(ll);k=int(np.argmax(ll))
            assert q['selected_half_life_Ma']==r.HL[k]
            assert q['selected_model']==('BM' if k==0 else 'OU')
    x,y=[p for p in d['panels'] if p['carrier']=='matched_shared']
    assert x['model']['support']==y['model']['support']
    print('PASS v160.1 source and exact shared support; ',c['moments'],'moment refits',c['slopes'],'slope checks',n,'covariance likelihood refits.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);main(p.parse_args())
