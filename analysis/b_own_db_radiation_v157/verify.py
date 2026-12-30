"""CI audit of anonymous whole-panel moment refits and fixed support."""
import argparse,importlib.util,pathlib,sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v157'),str(ROOT/'b_own_db_radiation_v155')]
from joint_replay import v,PAST,ALL,cc,PINS,EXPECTED
spec=importlib.util.spec_from_file_location('v155_verify',ROOT/'b_own_db_radiation_v155'/'verify.py')
prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
def check(m,groups,c):
    if m is None:return
    r=m['result'];s=m['support'];assert r['n']==s['rows'] and r['islands']==s['islands'] and r['genera']==s['genera'] and r['blocks']==s['blocks']
    assert r['endemic_species_rows']==s['endemic_species_island_rows']
    assert 0<=s['endemic_species_island_rows']<=s['species_island_rows']
    prev.check(r,groups,c)
    x=m['cv']
    if x:
        assert 0<=x['supported_folds']<=5
        for a in x.get('unique_mse_gain',{}).values():
            for b in a.values():
                assert b['min']<=b['mean']+1e-12<=b['max']+1e-12 and 0<=b['positive_folds']<=x['supported_folds']
def paired(p,g,c):
    assert p['baseline']['support']==p['extended']['support']
    check(p['baseline'],g,c);check(p['extended'],g,c)
def main(a):
    prev.selftest();prev.interaction_test();r=prev.read(a.results);assert r['recovery']==EXPECTED and r['artifact_pins']==PINS
    assert r['source_receipts']['flower']['distinct_cited_positive_site_link_claims']==276030
    assert r['source_receipts']['nonflower']['distinct_cited_positive_site_link_claims']==86003
    assert len(r['panels'])==9
    m={x['unc']:x for x in r['centroid_metadata']['panels'] if x['name']=='climate'}
    assert m[500]['centroids']==170170 and m[1000]['centroids']==203634
    c={'moments':0,'slopes':0}
    for p in r['panels']:
        check(p['global'],v.GROUPS,c);paired(p['historical'],PAST,c);check(p['no_lgm_connection'],v.GROUPS,c);check(p['remote_300km'],v.GROUPS,c)
        assert p['global']['support']['species_island_rows']<=p['carrier']['island_species_rows']
        for e in p.get('relations',[]):
            for x in e['context']:paired(x,ALL,c)
            d=e['direct'];check(d.get('result'),v.GROUPS,c);check(d.get('historical'),PAST,c)
        for x in p.get('both_flower_consumption',[]):
            for q in x['models'].values():
                assert q['n']==x['rows'] and q['islands']==x['islands'];prev.check(q,cc.GROUPS,c)
    coverage=prev.read(a.coverage)
    basic=r['panels'][0]['global']['support']
    assert coverage['coordinate_model_rows']==basic['rows'] and coverage['coordinate_species_island_rows']==basic['species_island_rows'] and coverage['coordinate_endemic_rows']==basic['endemic_species_island_rows']
    for mode,fields in coverage['traits'].items():
        for field,t in fields.items():
            for k,x in t.items():
                n=x['coordinate_species_island_rows'];m=x['trait_observed_rows'];assert n>=m>=0
                assert abs(x['trait_coverage']-m/n)<1e-12 if n else x['trait_coverage'] is None
            assert sum(x['coordinate_species_island_rows'] for x in t.values())==basic['species_island_rows']
            assert t['endemic']['coordinate_species_island_rows']==basic['endemic_species_island_rows']
    print('PASS v157 source counts, fixed support;',c['moments'],'anonymous whole-panel moment refits;',c['slopes'],'slope / contrast checks. Private joins and covariance computed owner-locally.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);p.add_argument('--coverage',required=True);main(p.parse_args())
