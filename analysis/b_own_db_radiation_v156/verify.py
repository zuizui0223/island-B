"""Verify source scan/match counts, common support, and anonymous moment refits."""
import argparse,pathlib,sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v155'))
# The filename collides with the predecessor; import via explicit pathname.
import importlib.util
spec=importlib.util.spec_from_file_location('v155_verify',ROOT/'b_own_db_radiation_v155'/'verify.py')
prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
from common_carrier import GROUPS
def main(a):
    prev.selftest();prev.interaction_test()
    f=prev.read(a.full);z=prev.read(a.common)
    assert f['source_receipts']==z['source_receipts'] and f['source_pins']==z['source_pins']
    src=f['source_receipts']
    for k in ('flower','nonflower'):
        assert src[k]['complete_scan'] and src[k]['source_rows']['raw_rows']==24577183
    assert src['flower']['distinct_cited_positive_site_link_claims']==276030
    assert src['nonflower']['distinct_cited_positive_site_link_claims']==86003
    assert src['nonflower']['exact_match']['positive_site_link_claims']==7654
    assert src['flower']['exact_match']['positive_site_link_claims']==30863
    c={'moments':0,'slopes':0}
    expected={'flower':(10783,104),'plant_consumption':(1152,52),'pathogen':(15,4),'parasite':(63,9),'explicit_dispersal':(25,2)}
    assert set(x['relation'] for x in f['panels'])==set(expected)
    for p in f['panels']:
        m=p['exact_native_matched'];assert (m['edges'],m['islands'])==expected[p['relation']]
        assert m['edges']<=p['exact_island_source']['edges']
        for t in p['count']:
            prev.contexts(t['counts'],c);prev.contexts(t['fraction'],c)
        for k in ('all','omitted'):prev.contexts(p.get('provider_common_support',{}).get(k,[]),c)
        prev.check(p['direct_partner']['fit'],prev.v.GROUPS,c)
        for j in p.get('joint',[]):
            prev.contexts(j['context'],c);prev.check(j.get('direct'),prev.v.GROUPS,c)
    for p in z['panels']:
        for q in p['paired_context']+p['single_context_past']:
            for m in q['models'].values():
                assert m['n']==q['rows'] and m['islands']==q['islands']
                prev.check(m,GROUPS,c)
    print('PASS v156',c['moments'],'anonymous whole-panel moment refits;',c['slopes'],'coefficient/contrast checks; actual scan receipts and exact matched support. No private rows on CI.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--full',required=True);p.add_argument('--common',required=True);main(p.parse_args())
