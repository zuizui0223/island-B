"""Independent anonymous structural trait refits and source exclusion audit."""
import argparse,importlib.util,pathlib,sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v159'),str(ROOT/'b_own_db_radiation_v158'),str(ROOT/'b_own_db_radiation_v157')]
import gift_structural_fit as g
spec=importlib.util.spec_from_file_location('v157_verify',ROOT/'b_own_db_radiation_v157'/'verify.py')
pr=importlib.util.module_from_spec(spec);spec.loader.exec_module(pr)
def main(a):
    x=pr.prev.read(a.results)
    assert x['source_pin']==g.PIN
    assert x['reference']=={'rows':1858,'species_island_rows':10132,'endemic_rows':622}
    r=x['source_query_counts'];assert r['planned']==r['successful']==1189 and sum(r['rows_by_trait'].values())==997852
    for k,v in x['source_audit'].items():
        assert v['raw_rows']==sum(v.get(t,0) for t in ('restricted_or_unverified_reference','taxonomy_or_derivation_exclusion','not_exact_own_name','invalid_value','eligible_rows'))
        assert v['unambiguous_species']<=v.get('eligible_rows',0)
    assert len(x['panels'])==12
    c={'moments':0,'slopes':0}
    cov={}
    for p in x['panels']:
        q=p['coverage'];assert q['endemic']['rows']==622 and q['other_native']['rows']==9510
        for t in q.values():assert 0<=t['covered']<=t['rows'] and abs(t['fraction']-t['covered']/t['rows'])<1e-12
        if p['min_refs']==1:cov[p['axis']]=q
        else:
            for k in q:assert q[k]['covered']<=cov[p['axis']][k]['covered']
        pr.check(p['model'],g.v.GROUPS,c)
    print('PASS public restricted-reference exclusions, coverage,',c['moments'],'moment refits;',c['slopes'],'coefficient/contrast checks')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);main(p.parse_args())
