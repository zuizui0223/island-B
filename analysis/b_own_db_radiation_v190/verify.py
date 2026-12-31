"""Verify aggregate replay, release overlaps, fixed carriers and niche arithmetic."""
import pathlib,json,gzip
import numpy as np
from scipy.stats import t
P=pathlib.Path(__file__).parent/'results'
s=json.loads((P/'support.json').read_text());src=json.loads((P/'source_receipt.json').read_text())
assert s['native_islands']==425 and s['native_species']==51881 and s['native_rows']==150531 and s['refresh']
assert src['source']['complete_scan'] and src['source']['source_rows']['raw_rows']==24407707
assert src['source']['archive_sha256']=='021a206a1459bcca7e251c73f5bd180fc3ac342a09c499855fe42e21fc09edcf'
assert src['source_archive_sha256']=='44026d0c8a687755382c277ed15315da3bca3a81a1ddcc820e79710bac122c88'
a=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(P.glob('replay.gz.part*')))))
for tag,report in a.items():
    r=report['result'];m=report['moments'];assert len(r['models'])==r['attempted'] and len(m)==r['fitted']
    for k,v in r['models'].items():
        assert (v['status']=='fit')==(k in m)
        if k not in m:continue
        M=m[k];B=np.linalg.solve(M['xx'],M['xy']);o=M['outcomes']
        for term,z in v['coefficients'].items():
            j=M['terms'].index(term)
            for i,y in enumerate(o):
                q=z[y];b=B[j,i];assert np.isclose(b,q['beta'],atol=1e-9)
                for scope,V in M['contracted_meat'][term].items():
                    G=M['clusters'][scope];se=np.sqrt(max(0,V[i]*G/(G-1)));w=t.ppf(.975,G-1)*se
                    assert np.allclose(q[scope],[b-w,b+w],atol=1e-8)
                if '_minus_' in y:
                    x,h=y.split('_minus_');assert np.allclose(B[:,i],B[:,o.index(x)]-B[:,o.index(h)],atol=1e-8)
    print('PASS',tag,r['fitted'],'of',r['attempted'],'aggregate models')
r=a['refresh']['result'];q=a['matched']['result'];n=a['niche']['result']
assert 12984+s['source']['new_release_additional_native_pairs']==s['native_positive_pairs']
assert 111+s['source']['new_release_islands_not_previously_matched']==s['native_local_islands']
assert q['cohort']['new_release_overlap_pairs']+q['cohort']['new_release_only_pairs']==s['source']['new_release_native_pairs']
assert sum(q['cohort']['added_pairs_by_existing_registry_guild'].values())==s['source']['new_release_additional_native_pairs']
assert q['fixed_outcomes']
for k in ('context_rows','islands'):assert s['thresholds']['strict'][k]<=s['thresholds']['moderate'][k]
for panel,t0 in s['thresholds']['strict']['panels'].items():
    t1=s['thresholds']['moderate']['panels'][panel]
    assert t0['rows']<=t1['rows'] and t0['islands']<=t1['islands']
    for level in ('strict','moderate'):
        k=f'{level}/{panel}/shared_'
        assert r['models'][k+'pool']['support']==r['models'][k+'portfolio']['support']==r['models'][k+'joint']['support']
        k=f'{level}/{panel}/'
        assert r['models'][k+'assurance']['support']==r['models'][k+'reduced_assurance']['support']==r['models'][k+'size_assurance']['support']
for lev in ['strict','moderate']:
    for panel in ['full','climate','dated','color_augmented']:
        for mode in ['base','reduced']:
            for effect in ['direct','assurance']:
                supports=[q['models'][f'{lev}/{panel}/{mode}/{pp}_predictor_{cc}_controls/{effect}']['support'] for pp in ['old','new'] for cc in ['old','new']]
                assert all(v==supports[0] for v in supports)
from observed_niche import metrics
x=({'a','b'},{'bee':2},{'s'})
y=({'b','c'},{'bee':1,'fly':1},{'s'})
j,h,shared=metrics(x,y)
assert np.isclose(j,2/3) and np.isclose(h,np.sqrt(1-1/np.sqrt(2))) and shared
assert n['support']['2visitors_2plants']['congener_matched_species_island_rows']>=n['support']['3visitors_2plants']['congener_matched_species_island_rows']
print('PASS exact source receipts, common-carrier replay and synthetic niche arithmetic')
