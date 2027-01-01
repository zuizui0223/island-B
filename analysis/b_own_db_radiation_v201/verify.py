"""Replay aggregate coefficients and cluster intervals; no private joins."""
import gzip,json,pathlib,numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
total=0
for filename in ('replay','dual_results','measured_results'):
    d=json.load(gzip.open(p/(filename+'.json.gz'),'rt'))
    if filename=='replay':
        s=d['source'];assert s['base_primary']==19965 and s['primary_edges']==20342 and s['primary_islands']==125
        assert sum(s['sources'][k]['novel_edges'] for k in ('Galapagos2013','Flores2002','Hummingbird2021'))==377
        assert s['all_edges']==20463 and len(s['galapagos_crosswalk'])==5
        for r in s['galapagos_crosswalk']:assert r['island_in_polygons'] and abs(r['compiled_rows']-r['source_links'])<=1
        assert [d['support'][k]['pairs'] for k in ('strict','strict/guild','strict/rare2','strict/rare3','all_congeners/rare2','all_congeners/rare3')]==[19592,36,19,9,464,319]
    elif filename=='dual_results':
        r=d['receipt'];assert r['strict_retained']==r['strict_v199']==19585 and r['strict_v201']==19592
        assert r['brood_external']['pairs_shared_clade']==4 and r['brood_external']['pairs_no_shared_clade']==3
        assert d['support']['3/expanded']['pairs']==319 and d['support']['3/anchor']['pairs']==209
        for k,q in d['results'].items():
            if not k.endswith('/guild_excess') or q['status']!='fit':continue
            a=d['results'][k.replace('guild_excess','replacement_excess')]
            b=d['results'][k.replace('guild_excess','identity_excess')]
            if a['status']=='fit' and b['status']=='fit':
                for f in q['coefficients']:
                    assert abs(sum(x['coefficients'][f]['beta'] for x in (q,a,b)))<1e-8,(k,f)
    else:
        r=d['receipt'];assert r['safeguard_identical']==r['safeguard_new_female_overlap']==1696
        assert r['direct_primary_rows']+r['estimated_primary_rows']+r['unclassified_primary_rows']==1442
        assert r['direct_bee_union_species']==59 and r['direct_bee_tongue']['measured_network_species']==44
        assert r['hawkmoth_measured_species']==300 and r['recorded_bee_itd']['measured_network_species']==472
    assert sum(q['status']=='fit' for q in d['results'].values())==len(d['moments'])
    for k,m in d['moments'].items():
        q=d['results'][k];X=np.array(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
        for f,s in q['coefficients'].items():
            j=m['terms'].index(f);b=B[j];assert np.isclose(b,s['beta'],atol=1e-8),(filename,k,f)
            for c,H in m['meat'].items():
                G=m['clusters'][c];w=t.ppf(.975,G-1)*np.sqrt(max(0,(V@H@V)[j,j]*G/(G-1)))
                assert np.allclose(s[c],[b-w,b+w],atol=1e-8),(filename,k,f,c)
    total+=len(d['moments']);print(filename,'PASS',len(d['moments']),'fits')
assert total==156
print('PASS',total,'replayed fits; private joins not rerun')
