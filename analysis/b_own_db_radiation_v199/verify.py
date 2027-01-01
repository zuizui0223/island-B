"""Reproduce weighted regression coefficients and clustered intervals from
privacy-preserving aggregate sufficient statistics, not private species joins."""
import gzip,json,pathlib,numpy as np
from scipy.stats import t
p=pathlib.Path(__file__).parent/'results'
sources=json.loads((p/'sources.json').read_text());assert sources['old_edges']==17097
assert sources['primary_edges']==19965 and sources['bee_union_edges']==20312
assert sum(x['novel_edges'] for k,x in sources['sources'].items() if k!='CuratedGloBI_bees')==sources['primary_edges']-sources['old_edges']
assert sources['bee_union_edges']-sources['primary_edges']==sources['sources']['CuratedGloBI_bees']['novel_edges']
total=0
for filename in ['primary','bee_union','symmetry','sensitivity','floral']:
    d=json.load(gzip.open(p/(filename+'.json.gz'),'rt'))
    if filename in ['primary','bee_union']:
        assert d['source']['old_edges']==17097
        assert d['source']['total_edges']==sources['primary_edges' if filename=='primary' else 'bee_union_edges']
        assert d['support']['strict']['pairs']==19585
        assert d['support']['strict/rare3']['pairs']<=d['support']['strict/rare2']['pairs']
    elif filename=='symmetry':
        assert d['receipt']['retained_fixed']==19585
        assert d['support']['fixed/all']['pairs']==10492
        assert d['support']['fixed/all']['different']==3
    elif filename=='sensitivity':
        assert d['support']['2/frozen_v198_pairs']['pairs']==d['support']['2/v198']['pairs']
    elif filename=='floral':
        assert d['support']['color/strict']['pairs']==316
    assert sum(q['status']=='fit' for q in d['results'].values())==len(d['moments'])
    for k,m in d['moments'].items():
        q=d['results'][k];X=np.array(m['xx']);V=np.linalg.inv(X);B=np.linalg.solve(X,m['xy'])
        for f,s in q['coefficients'].items():
            j=m['terms'].index(f);b=B[j];assert np.isclose(b,s['beta'],atol=1e-8),(filename,k,f)
            for c,H in m['meat'].items():
                G=m['clusters'][c];w=t.ppf(.975,G-1)*np.sqrt(max(0,(V@H@V)[j,j]*G/(G-1)))
                assert np.allclose(s[c],[b-w,b+w],atol=1e-8),(filename,k,f,c)
    total+=len(d['moments']);print(filename,'PASS',len(d['moments']),'fits')
print('PASS',total,'replayed fits; source accounting and fixed endemic carrier')
