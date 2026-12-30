"""CI check anonymous moment refits and fixed cohort coverage."""
import argparse,importlib.util,pathlib,sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v158'),str(ROOT/'b_own_db_radiation_v157')]
import trait_ontology as t
spec=importlib.util.spec_from_file_location('v157_verify',ROOT/'b_own_db_radiation_v157'/'verify.py')
prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
def main(a):
    t.f.selftest()
    assert t.norm('floral_symmetry','["actinomorphic","zygomorphic"]')==('actinomorphic','zygomorphic')
    assert t.norm('pollen_vector_mode','biotic')==('biotic',)
    assert t.norm('flower_primary_color','multicolored_variable') is None
    r=prev.prev.read(a.results);p=prev.prev.read(a.priority)
    assert r['coordinate_reference']=={'rows':1858,'species_island_rows':10132,'endemic_rows':622}
    assert p['species_island_rows']==622 and p['distinct_endemic_species']==618
    assert p['missing_by_axis']['pollination_guild']=={'rows':542,'species':538}
    c={'moments':0,'slopes':0}
    for q in r['panels']:
        z=q['coverage_on_reference'];assert z['endemic']['rows']==622 and z['other_native']['rows']==9510
        for x in z.values():assert 0<=x['covered']<=x['rows'] and abs(x['fraction']-x['covered']/x['rows'])<1e-12
        prev.check(q['global'],t.v.GROUPS,c)
    assert len(r['panels'])==13
    s=prev.prev.read(a.regional);assert s['source_receipts']['canary_morphology']['http_status']==401 and s['source_receipts']['aride_visits']['http_status']==401
    g=prev.prev.read(a.galapagos);assert g['source_records']==81 and g['source_species']==45
    for q in g['panels']:
        assert 0<=q['new_endemic_rows']<=q['new_rows']<=q['regional_matched_rows']
        for x in ['before','after']:
            if x in q:prev.check(q[x]['global'],t.v.GROUPS,c)
    print('PASS v158',c['moments'],'whole-panel moments;',c['slopes'],'coefficient/contrast checks; fixed priority, source gates and coverage')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['results','priority','regional','galapagos']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
