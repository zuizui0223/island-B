"""Verify aggregate empirical support and genuinely refit anonymous moments when supported."""
import argparse,gzip,json,pathlib,sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v150'),str(ROOT/'b_own_db_radiation_v151')]
from compare_drivers import GROUPS,PINS,solve
from verify import eq
def main(path):
    r=json.loads(gzip.decompress(pathlib.Path(path).read_bytes()))
    assert r['source_pins']==PINS
    assert set(r['sources'])<=set(['eu','wol','globi'])
    assert len(r['panels'])==5*len(r['sources'])
    checks=refits=0
    for name,d in r['sources'].items():
        t=d['receipt'];m=t['exact_match'];assert m['islands']>=d['known_native_islands']>=d['climate_and_status_islands']
        assert d['native_status_exact_island_plant_pairs']>=d['climate_and_status_island_plant_pairs']
        if name=='eu':assert t['source_original_rows']==623476 and t['source_original_studies']==54
        assert not t['own_db_read']
    for p in r['panels']:
        s=p['support'];x=p['geographic_model'];f=x['fit']
        assert f['neighborhoods']<=s['islands']<=r['sources'][p['source']]['climate_and_status_islands']
        assert f['n']<=s['island_genus_rows']
        if s['island_genus_rows']:
            assert s['endemic_species_rows']<=s['co_sampled_species_rows']
            assert 0<=s['mean_genus_island_visitor_sorensen']<=1
            assert -1<=s['mean_genus_island_visitor_excess']<=1
            assert 0<=s['mean_genus_island_visitor_guild_js']<=1
        if f['status']!='fit':continue
        assert f['n']>=200 and f['neighborhoods']>=30 and f['blocks']>=15
        score=x['driver_blocks'];slopes=score['slopes']
        for m in f['models']:
            pred=m['predictor'];resp=m['response']
            if m['type']=='paired_difference':
                a,b=resp.split(' minus ');assert abs(slopes[a][pred]-slopes[b][pred]-m['beta'])<1e-8
            else:assert abs(slopes[resp][pred]-m['beta'])<1e-8
            checks+=1
        if 'anonymous_moments' in x:eq(solve(x['anonymous_moments'],GROUPS),score);refits+=1
    print('PASS source receipts and co-survey support',len(r['panels']),'panels;',checks,'slope checks,',refits,'anonymous moment refits. Zero refits means insufficient empirical support, not a negative effect.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',required=True);main(p.parse_args().input)
