"""Replay aggregate whole-panel weighted solutions and match v150/v153 unweighted fits."""
import argparse,gzip,json,pathlib
import numpy as np
from robustness import v,GROUPS,KEY,selftest
def read(p):return json.loads(gzip.decompress(pathlib.Path(p).read_bytes()))
def eq(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        for k in a:eq(a[k],b[k])
    else:assert np.isclose(a,b,atol=1e-8,rtol=1e-8),(a,b)
def check(r,groups,c):
    if r['status']!='fit':return
    assert r['n']>=200 and r['islands']>=30 and r['blocks']>=15 and r['genera']>=20
    slopes=r['driver_blocks']['slopes']
    for m in r['models']:
        p=m['predictor'];y=m['response']
        if m['type']=='paired_difference':
            a,b=y.split(' minus ');est=slopes[a][p]-slopes[b][p]
        else:est=slopes[y][p]
        assert np.isclose(est,m['beta'],atol=1e-8,rtol=1e-8)
        c['models']+=1
    if 'anonymous_moments' in r:
        eq(v.solve(r['anonymous_moments'],groups),r['driver_blocks']);c['moments']+=1
def against(r,old,rename=None):
    assert r['status']==old['fit']['status'] and r['n']==old['fit']['n'] and r['islands']==old['fit']['neighborhoods']
    if r['status']!='fit':return
    ss=r['driver_blocks']['slopes'];oo=old['driver_blocks']['slopes']
    for y,x in ss.items():
        for k,z in x.items():assert np.isclose(z,oo[y][rename.get(k,k) if rename else k],atol=1e-8,rtol=1e-8),(y,k,z,oo[y])
def main(a):
    selftest();r=read(a.robustness);g=read(a.geography);old=read(a.v153);geo=read(a.v150)
    assert r['source_pins']==g['source_pins']==old['source_pins']==v.PINS
    assert r['edge_union']==old['union_coverage']['all_sources']
    c={'moments':0,'models':0}
    for p in r['panels']:
        prior=next(x for x in old['context_panels'] if x['source_mode']=='all_sources' and all(x[k]==p[k] for k in ['trait_mode','axis','min_congeners']))
        for x in p['models']:
            rr=x['result'];check(rr,GROUPS,c);s=p[x['support']+'_coverage'];assert rr['n']==s['rows'] and rr['islands']==s['islands']
            if x['support']=='original_10' and not x['weighted']:against(rr,prior['extended'],{KEY:'union_nonfocal_visitor_entropy'})
            for k in ('leave_one_block','leave_one_island'):
                if x.get(k):
                    d=x[k];assert d['supported_deletions']<=d['planned_deletions']
                    for m in d['contrasts'].values():assert m['min']<=m['max'] and 0<=m['same_sign']<=d['supported_deletions']
        for k in ['all_sources','omitted']:check(p['provider_common_support'][k],GROUPS,c)
    for p in g['matched']:
        prior=next(x for x in geo['panels'] if x['primary'] and x['mode']==p['trait_mode'] and x['axis']==p['axis']) if p['trait_mode']=='reported' else None
        for x in p['fits']:
            rr=x['result'];check(rr,v.GROUPS,c)
            if prior and not x['weighted'] and rr['status']=='fit':against(rr,prior[p['scope']])
    for p in g['all_status']:
        for x in p['fits']:check(x['result'],v.GROUPS,c)
    assert c['moments']>=10
    print('PASS',c['moments'],'whole-panel aggregate matrix refits,',c['models'],'slope/contrast checks; v150/v153 exact unweighted regression replay. Private inputs, cluster intervals and deletion subsets not replayed on CI.')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('robustness','geography','v153','v150'):p.add_argument('--'+k,required=True)
    main(p.parse_args())
