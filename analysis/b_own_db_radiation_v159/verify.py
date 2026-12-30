"""Independent anonymous result verification; private raw joins remain local."""
import argparse,importlib.util,pathlib,sys,math
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v159'),str(ROOT/'b_own_db_radiation_v158'),str(ROOT/'b_own_db_radiation_v157')]
import endemic_pairs as p,raster_availability as r
spec=importlib.util.spec_from_file_location('v157_verify',ROOT/'b_own_db_radiation_v157'/'verify.py')
prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
def main(a):
    p.selftest();r.selftest();p.f.selftest()
    d=prev.prev.read(a.ontology);e=prev.prev.read(a.pairs);z=prev.prev.read(a.raster)
    ref={'rows':1858,'species_island_rows':10132,'endemic_rows':622}
    assert d['coordinate_reference']==e['reference']==z['reference']==ref
    s=d['globi_source_receipt'];assert s==e['source'] and s['complete_scan']
    assert s['source_rows']['raw_rows']==24577183 and s['distinct_cited_claims']==322409 and s['with_valid_coordinates']==265525
    assert sum(s['by_relation'].values())==s['distinct_cited_claims']
    assert z['source']['provider']=='WorldClim_2.1_1970-2000' and len(z['source']['raster_sha256'])==4
    c={'moments':0,'slopes':0}
    for q in d['panels']:
        co=q['coverage_on_reference'];assert co['endemic']['rows']==622 and co['other_native']['rows']==9510
        for v in co.values():assert 0<=v['covered']<=v['rows'] and abs(v['fraction']-v['covered']/v['rows'])<1e-12
        prev.check(q['global'],p.v.GROUPS,c)
    ns={q['axis']:q['coverage_on_reference']['endemic']['covered'] for q in d['panels']}
    assert (ns['any_flower_min1'],ns['any_flower_min2'],ns['pollination_min1'],ns['pollination_min2'])==(32,8,7,0)
    assert len(e['panels'])==7 and len(z['panels'])==6
    fam=[]
    for q in e['panels']:
        s=q['support'];prev.check(q['drivers'],p.v.GROUPS,c)
        if not q['means']:continue
        assert s['en_pairs']>=s['rows']*2 and s['nn_pairs']>=s['rows']
        assert s['endemic_species_island_rows']>=s['rows'] and s['species_island_rows']-s['endemic_species_island_rows']>=2*s['rows']
        for m in q['means'].values():
            assert m['rows']==s['rows'] and m['islands']==s['islands']
            if 'p' in m:assert m['lo']<=m['mean']<=m['hi'] and 0<=m['p']<=1
            fam.append(m)
    assert len(fam)==20
    h=0
    for i,m in enumerate(sorted(fam,key=lambda q:q.get('p',1))):
        h=max(h,min(1,(20-i)*m.get('p',1)));assert abs(h-m['holm_planned'])<1e-12
    for q in z['panels']:
        prev.check(q['model'],p.v.GROUPS,c)
        assert q['model']['support']['rows']<=q['before_raster_join_rows']
    print('PASS B v159 full source audit, common carriers, paired geometry/means, raster correction,',c['moments'],'moment refits;',c['slopes'],'coefficient/contrast checks')
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ['ontology','pairs','raster']:a.add_argument('--'+k,required=True)
    main(a.parse_args())
