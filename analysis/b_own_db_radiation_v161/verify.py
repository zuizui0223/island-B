"""CI replay on anonymous whole-panel sufficient moments, never private rows."""
import argparse,importlib.util,pathlib,sys
from metrics import selftest
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v160'))
spec=importlib.util.spec_from_file_location('verify160',ROOT/'b_own_db_radiation_v160'/'verify.py')
v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
def main(a):
    selftest();d=v.prev.prev.read(a.results);s=d['source_receipt']
    assert s['noori']['counts']['source_rows']==483440
    assert s['noori']['counts']['explicit_positive_species_level_rows']==85875
    assert s['noori']['island_claims']==7493 and s['noori']['islands']==147
    assert s['fontaine']['counts']['source_rows']==87385
    assert s['fricke']['counts']['island_positive_claims']==3616
    c={'moments':0,'slopes':0};a0=d['network_audit']
    assert a0['flower_expanded_native']['unique_edges']>=a0['flower_old_native']['unique_edges']
    assert a0['flower_expanded_native']['islands']>=a0['flower_old_native']['islands']
    assert a0['flower_expanded_all']['unique_edges']>=a0['flower_expanded_native']['unique_edges']
    assert d['strict_clades_total']==295
    seen=set()
    for p in d['panels']:
        k=(p['source_scope'],p['axis'],p['metric_family']);assert k not in seen;seen.add(k)
        x=p['paired'];assert x['baseline']['support']==x['extended']['support']
        for kind,groups in [('baseline',x['baseline_groups']),('extended',x['groups'])]:
            v.prev.check(x[kind],groups,c)
        if x['extended']['result']['status']=='fit':
            assert len(x['groups'])>len(x['baseline_groups'])
    assert len(seen)>=44 and c['moments']>=6
    print('PASS v161: source counts, paired fixed support,',len(seen),'panels,',c['moments'],'anonymous moment refits,',c['slopes'],'slope and contrast checks; private original joins owner-local.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);main(p.parse_args())
