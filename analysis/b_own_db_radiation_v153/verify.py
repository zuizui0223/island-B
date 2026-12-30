"""Anonymous fit verification; actual global cross-product refit if available."""
import argparse,gzip,json,pathlib,sys
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v150'))
from compare_drivers import PINS,GROUPS,solve
def eq(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        for k in a:eq(a[k],b[k])
    else:assert np.isclose(a,b,atol=1e-8,rtol=1e-8),(a,b)
from integrate import FOCUS
def check_fit(x,groups,counter):
    f=x['fit']
    if f['status']!='fit':return
    assert f['n']>=200 and f['neighborhoods']>=30 and f['blocks']>=15 and f['genera']>=20
    y=x['driver_blocks'];slopes=y['slopes']
    for m in f['models']:
        p=m['predictor'];r=m['response']
        if m['type']=='paired_difference':
            a,b=r.split(' minus ');z=slopes[a][p]-slopes[b][p]
        else:z=slopes[r][p]
        assert abs(z-m['beta'])<1e-8
        counter['slopes']+=1
    if 'anonymous_moments' in x:
        eq(solve(x['anonymous_moments'],groups),y);counter['moments']+=1
def context(p,c):
    b=p['same_support_baseline']['fit'];e=p['extended']['fit']
    assert b['n']==e['n'] and b['neighborhoods']==e['neighborhoods']
    assert e['neighborhoods']<=p['coverage_before_repeat_genus']['islands']
    check_fit(p['same_support_baseline'],GROUPS,c)
    check_fit(p['extended'],{**GROUPS,'observed_interaction_union':[FOCUS]},c)
def read(p):return json.loads(gzip.decompress(pathlib.Path(p).read_bytes()))
def main(a):
    r=read(a.union);b=read(a.count)
    assert r['source_pins']==b['source_pins']==PINS
    assert r['globi_full_scan_integrated']==b['globi_full_scan_integrated']
    if r['globi_full_scan_integrated']:
        x=r['source_receipts']['globi'];assert x['complete_scan'] and x['source_rows']['raw_rows']==24577183
        assert x['exact_match']['positive_site_link_claims']<=x['distinct_cited_positive_site_link_claims']
        assert r['source_receipts']==b['source_receipts']
        assert r['union_coverage']['all_sources']['deduplicated_positive_island_links']<=sum(x['deduplicated_positive_island_links'] for x in r['per_source_union_coverage'].values())
    c={'moments':0,'slopes':0}
    for p in r['context_panels']:
        assert p['coverage_before_repeat_genus']['islands']<=r['union_coverage'][p['source_mode']]['islands']
        context(p,c)
    for p in r['realized_panels']:
        assert p['geographic_model']['fit']['neighborhoods']<=p['support']['islands']
        check_fit(p['geographic_model'],GROUPS,c)
        if 'actual_nonfocal_context_model' in p:context(p['actual_nonfocal_context_model'],c)
    for p in b['panels']:
        for k in ('fit','count_fit','fraction_fit'):
            if k in p:check_fit(p[k],GROUPS,c)
        context(p['actual_context_fit'],c)
    assert c['moments']>=3
    print('PASS full source archive receipt, cross-source deduplication and support gates;',c['moments'],'actual whole-panel moment refits;',c['slopes'],'slope/contrast checks. Cluster uncertainty and protected row-level geography not rerun.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--union',required=True);p.add_argument('--count',required=True);main(p.parse_args())
