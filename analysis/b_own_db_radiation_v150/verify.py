"""Public, genuine re-fit of whole-panel OLS from aggregated global moments;
no private row-level replay. CV and cluster uncertainty are owner-local summaries."""
import argparse,gzip,json,pathlib
import numpy as np
from compare_drivers import solve,PINS,GROUPS
def eq(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        for k in a:eq(a[k],b[k])
    else:assert np.isclose(a,b,atol=1e-8,rtol=1e-8),(a,b)
def main(a):
    r=json.loads(gzip.decompress(pathlib.Path(a.input).read_bytes()));assert r['source_pins']==PINS and r['groups']==GROUPS
    assert len(r['panels'])==22 and r['main_contrasts_tests']==459 and r['interaction_contrasts_tests']==27
    refits=[];checks=0
    for p in r['panels']:
        for name,entry in p.items():
            if not isinstance(entry,dict) or 'fit' not in entry:continue
            fit=entry['fit']
            assert fit['matched_endemic_rows']<=fit['matched_species_rows']
            if fit['status']!='fit':continue
            score=entry['driver_blocks'];slopes=score['slopes']
            for m in fit['models']:
                y=m['response'];x=m['predictor']
                val=slopes[y][x] if m['type']=='slope' else slopes[y.split(' minus ')[0]][x]-slopes[y.split(' minus ')[1]][x]
                assert abs(m['beta']-val)<1e-8
                for key in ('p','p_holm_paired','p_holm_primary_family'):
                    if key in m:assert 0<=m[key]<=1
                checks+=1
            if 'anonymous_moments' in entry:
                refit=solve(entry['anonymous_moments'],GROUPS);eq(refit,score)
                refits.append({'axis':p['axis'],'n':fit['n'],'islands':fit['neighborhoods'],'recalculated':refit})
            for kind in ('held_sector','held_spatial_blocks'):
                if kind not in entry:continue
                c=entry[kind];assert 0<=c['valid_sectors']<=c['planned_folds'] and c['held_rows']<=fit['n']
                if not c['valid_sectors']:continue
                for name,g in c['unique_mse_gain'].items():
                    for y,v in g.items():
                        assert v['min']<=v['mean']+1e-12<=v['max']+1e-12
                        assert 0<=v['positive_sectors']<=c['valid_sectors']
                    for pair,v in c['paired_gain_difference'][name].items():
                        y,z=pair.split(' minus ');assert np.isclose(v['mean'],g[y]['mean']-g[z]['mean'])
            assert all(-1e-8<=v<=1+1e-8 for g in score['unique_delta_r2'].values() for v in g.values())
    assert {x['axis'] for x in refits}=={'coordinate_only','pollination'}
    out={'status':'PASS','recalculated_whole_panel_models':refits,'paired_and_slope_checks':checks,'panels':len(r['panels']),'limits':'Only anonymous global moments refit here; local row-level cluster and held-region estimates checked for arithmetic consistency, not rerun.'}
    pathlib.Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False));print('PASS',len(refits),'whole-panel moment refits',checks,'slope/contrast checks')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);main(p.parse_args())
