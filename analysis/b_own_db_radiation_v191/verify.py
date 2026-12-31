"""Recompute aggregate models and intervals; check exact pair accounting."""
import pathlib,json,gzip,sys,numpy as np
from scipy.stats import t
P=pathlib.Path(__file__).parent/'results'
a=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(P.glob('replay.gz.part*')))))
for tag,z in a.items():
    r=z['result'];m=z['moments'];assert len(r['models'])==r['attempted'] and len(m)==r['fitted']
    for key,q in r['models'].items():
        assert (q['status']=='fit')==(key in m)
        if key not in m:continue
        M=m[key];B=np.linalg.solve(M['xx'],M['xy'])
        for term,v in q['coefficients'].items():
            j=M['terms'].index(term);v={'contrast':v} if tag=='paired_excess' else v
            for i,y in enumerate(M['outcomes']):
                b=B[j,i];assert np.isclose(b,v[y]['beta'],atol=1e-9)
                for scope,V in M['contracted_meat'][term].items():
                    G=M['clusters'][scope];se=np.sqrt(max(0,V[i]*G/(G-1)));w=t.ppf(.975,G-1)*se
                    assert np.allclose(v[y][scope],[b-w,b+w],atol=1e-8)
                if '_minus_' in y:
                    x,h=y.split('_minus_');assert np.allclose(B[:,i],B[:,M['outcomes'].index(x)]-B[:,M['outcomes'].index(h)],atol=1e-8)
    print('PASS',tag,r['fitted'],'of',r['attempted'],'aggregate models')
s=a['macro']['result']['support'];p=a['pairs']['result']['support'];e=a['paired_excess']['result']['support']
assert (s['native_rows'],s['native_species'],s['native_islands'])==(150531,51881,425)
assert s['alias']==p['alias_recovery']
assert s['native_positive_pairs']==15650+s['alias']['additional_pairs']
assert s['alias']['raw_links_after']==s['native_positive_pairs']
assert not s['locality_included']
for k,v in p['panels'].items():
    assert sum(x['raw_pair_rows'] for x in v['classes'].values())==v['raw_pair_rows']
    assert e[k+'/all']['different_pairs']<=sum(x['raw_pair_rows'] for c,x in v['classes'].items() if c.startswith('between') and c!='between_island_same_species')
    assert e[k+'/all']['same_pairs']<=v['classes']['between_island_same_species']['raw_pair_rows']
    assert e[k+'/shared_study_only']['rows']<=e[k+'/all']['rows']
assert e['3/all']['rows']<=e['2/all']['rows']
q=json.loads((P/'strict_alias_source_receipt.json').read_text())
assert q['complete_scan'] and q['counts']['raw_rows']==8027888 and q['counts']['exact_plant_labels']==11628 and not q['own_db_read']
g=json.loads((P/'gazetteer_receipt.json').read_text()); assert g['complete_scan'] and g['counts']['islands']==166983
print('PASS fixed own-DB carrier, exact source receipts and matched geographic-pair accounting')
