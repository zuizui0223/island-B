"""CI refit of whole-panel anonymous moments, plus aggregate support checks."""
import argparse,gzip,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v150'))
from compare_drivers import GROUPS,PINS,solve
from verify import eq
from fit_globi import FOCUS,MODES,AXES
from globi_source import PIN,NROW
def main(path):
    r=json.loads(gzip.decompress(pathlib.Path(path).read_bytes()))
    assert r['source_pins']==PINS and r['source_receipt']['archive_sha256']==PIN
    assert r['source_receipt']['complete_scan'] and r['source_receipt']['source_rows']['raw_rows']==NROW
    assert len(r['panels'])==18 and r['planned_slope_family']==69 and r['planned_paired_family']==99
    assert {(p['trait_mode'],p['axis'],p['source_mode']) for p in r['panels']}=={(t,a,m) for t,a in AXES for m in MODES}
    tests=0;refits=0
    for p in r['panels']:
        x,y=p['same_support_baseline']['fit'],p['extended']['fit']
        assert x['n']==y['n'] and x['neighborhoods']==y['neighborhoods']
        assert y['neighborhoods']<=p['coverage_before_repeat_genus']['islands']<=r['source_coverage'][p['source_mode']]['exact_islands']
        assert y['matched_endemic_rows']<=y['matched_species_rows']
        if y['status']!='fit':continue
        assert y['n']>=200 and y['neighborhoods']>=30 and y['blocks']>=15
        blocks={**GROUPS,'observed_interaction_composition':[FOCUS]}
        score=p['extended']['driver_blocks'];slopes=score['slopes']
        for m in y['models']:
            resp=m['response'];pred=m['predictor'];beta=m['beta']
            if m['type']=='paired_difference':
                i,j=resp.split(' minus ');assert abs(slopes[i][pred]-slopes[j][pred]-beta)<1e-8
            else:assert abs(slopes[resp][pred]-beta)<1e-8
            if 'p_holm_globi_family' in m:assert m['p']<=m['p_holm_globi_family']<=1
            tests+=1
        if 'anonymous_moments' in p['extended']:
            eq(solve(p['extended']['anonymous_moments'],blocks),score);refits+=1
        assert all(-1e-8<=z<=1+1e-8 for g in score['unique_delta_r2'].values() for z in g.values())
    print('PASS',len(r['panels']),'support checks,',tests,'slope/contrast checks,',refits,'actual anonymous moment refits. No row-level replay.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',required=True);main(p.parse_args().input)
