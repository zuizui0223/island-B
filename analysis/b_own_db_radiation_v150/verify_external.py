"""Read back aggregate independent-source overlap and same-support fit summaries."""
import argparse,gzip,json,pathlib,math
p=argparse.ArgumentParser();p.add_argument('--input',required=True);a=p.parse_args()
r=json.loads(gzip.decompress(pathlib.Path(a.input).read_bytes()))
assert r['sources']['glopl']['exact_islands']==37 and r['sources']['glopl']['original_experiment_rows']==485
assert r['sources']['wol']['exact_islands']==18 and r['sources']['wol']['networks']==78
assert r['sources']['wol']['positive_links']==11959
for q in r['panels']:
    x=q['same_support_baseline']['fit'];y=q['extended']['fit']
    assert x['n']==y['n'] and x['neighborhoods']==y['neighborhoods']
    assert y['neighborhoods']<=q['coverage_before_repeat_genus']['islands']<=r['sources'][q['source']]['exact_islands']
    if y['status']=='fit':
        assert y['n']>=200 and y['neighborhoods']>=30 and y['blocks']>=15
        slopes=q['extended']['driver_blocks']['slopes']
        for m in y['models']:
            resp=m['response'];p=m['predictor']
            if m['type']=='paired_difference':
                i,j=resp.split(' minus ');assert abs(slopes[i][p]-slopes[j][p]-m['beta'])<1e-8
            else:assert abs(slopes[resp][p]-m['beta'])<1e-8
    if q['source'] in ['glopl','wol']:assert y['status']=='insufficient support'
print('PASS exact source overlap, common-support animal/interaction analysis gates, all available paired slopes:',len(r['panels']),'panels')
