"""Check actual anonymous moments and all slopes/contrasts; no private inputs on CI."""
import argparse,gzip,json,pathlib,sys
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v154'))
from robustness import v,fit,selftest
from past_connectivity_fit import GROUPS as PAST
from fit_interactions import GROUPS as INTERACTION,selftest as interaction_test
def read(path):
    p=pathlib.Path(path);return json.loads(gzip.decompress(p.read_bytes()) if p.suffix=='.gz' else p.read_bytes())
def eq(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        for k in a:eq(a[k],b[k])
    else:assert np.isclose(a,b,atol=1e-8,rtol=1e-8),(a,b)
def check(r,groups,c):
    if not r or r['status']!='fit':return
    assert r['n']>=200 and r['islands']>=30 and r['genera']>=20 and r['blocks']>=15
    slopes=r['driver_blocks']['slopes']
    for x in r['models']:
        y=x['response'];k=x['predictor']
        if x['type']=='paired_difference':
            a,b=y.split(' minus ');est=slopes[a][k]-slopes[b][k]
        else:est=slopes[y][k]
        assert np.isclose(x['beta'],est,atol=1e-8,rtol=1e-8);c['slopes']+=1
    if 'anonymous_moments' in r:
        eq(v.solve(r['anonymous_moments'],groups),r['driver_blocks']);c['moments']+=1
def contexts(rows,c):
    for x in rows:
        b=x['baseline'];e=x['extended'];assert b['n']==e['n']==x['rows'];assert b['islands']==e['islands']==x['islands']
        check(b,v.GROUPS,c);check(e,INTERACTION,c)
def main(a):
    selftest();interaction_test();p=read(a.past);r=read(a.receipt)
    assert r['source_rows']['raw_rows']==24577183 and r['complete_scan'] and r['distinct_cited_positive_site_link_claims']==86003
    assert {x['relation']:x['claims'] for x in r['by_relation']}=={'explicit_dispersal':445,'parasite':1126,'pathogen':582,'plant_consumption':83850}
    assert p['match_audit']['source_rows']==17883 and p['match_audit']['match_thresholds']['0.9']['islands']==4526
    c={'moments':0,'slopes':0}
    for q in p['panels']:
        for x in q['fits']:
            check(x['result'],PAST if x['with_past'] else v.GROUPS,c)
            assert x['result']['n']==q['support']['rows']
        if 'interactions' in q:check(q['interactions'],{**PAST,'past_x_current':['outer_gap_x_no_lgm','inner_gap_x_no_lgm']},c)
    if a.cv:
        for q in read(a.cv)['panels']:
            x=q['result'];assert x['supported_folds']<=5
            for z in x.get('unique_mse_gain',{}).values():
                for y in z.values():assert y['min']<=y['mean']+1e-12<=y['max']+1e-12 and 0<=y['positive_folds']<=x['supported_folds']
    if a.strata:
        for q in read(a.strata)['panels']:
            for x in q['strata'].values():check(x,v.GROUPS,c)
            check(q['pooled'],{**PAST,'historical_x_environment':['within_climate_x_no_lgm','within_relief_x_no_lgm','within_fragment_x_no_lgm']},c)
    if a.interactions:
        z=read(a.interactions)
        for p in z['panels']:
            assert p['exact_native_matched']['edges']<=p['exact_island_source']['edges']
            for t in p['count']:
                contexts(t['counts'],c);contexts(t['fraction'],c)
            if 'provider_common_support' in p:
                for k in ('all','omitted'):contexts(p['provider_common_support'][k],c)
            check(p['direct_partner']['fit'],v.GROUPS,c)
            for j in p.get('joint',[]):
                contexts(j['context'],c);check(j.get('direct'),v.GROUPS,c)
    print('PASS',c['moments'],'whole-panel moment refits and',c['slopes'],'slope/contrast checks. Private rows, exact point matching, cluster intervals and held-block predictions not replayed on CI.')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('past','receipt','cv','strata','interactions'):p.add_argument('--'+k,required=k in ('past','receipt'))
    main(p.parse_args())
