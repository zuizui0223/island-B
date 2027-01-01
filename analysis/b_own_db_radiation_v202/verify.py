"""Verify aggregate normal equations and probability closure; no private joins."""
import gzip,json,pathlib,numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
s=json.loads((p/'source_receipt.json').read_text())
assert s['base_edges']==20342 and s['primary_edges']==20353 and s['new_islands']==125
assert s['ogasawara_novel_edges']==0 and s['hawaii_2019']['new_pairs']==11 and s['classifiable_novel_edges']==11
m=json.loads((p/'mallorca_fourarm_receipt.json').read_text())
assert m['sites']==6 and m['site_years']==12 and m['matched_fourarm_patches']==107
assert m['named_visitor_species']==0 and m['not_macro_panel']
a=m['site_year_equal_means']
assert np.isclose(m['autonomous_relative_to_open'],a['Muselina']/a['Control'])
assert a['Pollen']>a['Control']>a['Muselina']>a['Tul']
r=json.loads((p/'range_cases_receipt.json').read_text())
assert len(r['shared_raw_visitor_labels'])==1
total=0
for filename in ('replay','dual_results','measured_results','crossed_results'):
    d=json.load(gzip.open(p/(filename+'.json.gz'),'rt'))
    if filename=='replay':
        assert [d['support'][k]['pairs'] for k in ('strict','strict/guild','strict/rare2','strict/rare3','all_congeners/rare2','all_congeners/rare3')]==[19836,36,19,9,464,319]
    elif filename=='dual_results':
        r=d['receipt'];assert r['strict_retained']==r['strict_v199']==19585 and r['strict_v202']==19836
        assert d['support']['3/expanded']['pairs']==319 and d['support']['3/anchor']['pairs']==209
        for k,q in d['results'].items():
            if not k.endswith('/guild_excess') or q['status']!='fit':continue
            a=d['results'][k.replace('guild_excess','replacement_excess')]
            b=d['results'][k.replace('guild_excess','identity_excess')]
            if a['status']==b['status']=='fit':
                for f in q['coefficients']:
                    assert abs(sum(x['coefficients'][f]['beta'] for x in (q,a,b)))<1e-8,(k,f)
    elif filename=='measured_results':
        r=d['receipt'];assert r['direct_bee_tongue_allsex_source']['union_species']==167
        assert r['direct_bee_tongue_allsex']['measured_network_species']==52
        assert r['direct_bee_tongue_female_source']['union_species']==104
        assert d['support']['direct_bee_tongue_allsex/2/strict_qualified']['pairs']==0
    else:
        assert [d['support'][str(i)]['pairs'] for i in (1,2,3)]==[56,27,18]
        for m,s in d['support'].items():
            for k in ('plant','geo','joint'):assert np.isclose(sum(s[k].values()),1)
        for k,q in d['results'].items():
            if '/guild_' not in k or q['status']!='fit':continue
            a=d['results'][k.replace('/guild_','/replacement_')]
            b=d['results'][k.replace('/guild_','/identity_')]
            if a['status']==b['status']=='fit':
                for f in q['coefficients']:
                    assert abs(sum(x['coefficients'][f]['beta'] for x in (q,a,b)))<1e-8
    assert sum(q['status']=='fit' for q in d['results'].values())==len(d['moments'])
    for k,m in d['moments'].items():
        q=d['results'][k];X=np.array(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
        for f,s in q['coefficients'].items():
            j=m['terms'].index(f);b=B[j];assert np.isclose(b,s['beta'],atol=1e-8),(filename,k,f)
            for c,H in m['meat'].items():
                G=m['clusters'][c];w=t.ppf(.975,G-1)*np.sqrt(max(0,(V@H@V)[j,j]*G/(G-1)))
                assert np.allclose(s[c],[b-w,b+w],atol=1e-8),(filename,k,f,c)
    total+=len(d['moments']);print(filename,'PASS',len(d['moments']),'fits')
assert total==174
print('PASS',total,'replayed fits; private joins not rerun')
