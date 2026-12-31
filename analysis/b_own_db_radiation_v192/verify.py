"""Replay numeric descriptive results and regression coefficients/intervals."""
import gzip,json,pathlib,numpy as np
from scipy.stats import t
a=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted((pathlib.Path(__file__).parent/'results').glob('replay.gz.part*')))))
for panel in ['baseline','recent']+(['canary'] if 'canary' in a else []):
    z=a[panel];r=z['result'];m=z['model_moments']
    assert len(r['models'])==r['attempted'] and len(m)==r['fitted']
    for key,q in r['models'].items():
        assert (q['status']=='fit')==(key in m)
        if key not in m:continue
        M=m[key];B=np.linalg.solve(M['xx'],M['xy']);V=np.linalg.inv(M['xx'])
        for term,v in q['coefficients'].items():
            j=M['terms'].index(term);b=B[j];assert np.isclose(b,v['beta'],atol=1e-9)
            for c,H in M['meat'].items():
                G=M['clusters'][c];se=np.sqrt(max(0,(V@H@V)[j,j]*G/(G-1)));w=t.ppf(.975,G-1)*se
                assert np.allclose(v[c],[b-w,b+w],atol=1e-8)
    for key,q in r['exploratory'].items():
        p=z['descriptive_moments'][key]
        for res,mm in [(q['all'],p['all'])]+[(u,p['by_block'][b]) for b,u in q['by_block'].items()]:
            n=mm['n'];assert n==res['units']
            if n:
                S=np.array(mm['sum']);Q=np.array(mm['cross']);assert np.isclose(res['mean'],S[2]/n)
                D=Q-np.outer(S,S)/n
                for i,c in enumerate(['fd_correlation','pool_turnover_correlation']):
                    if res[c] is not None:
                        assert n>=3 and np.isclose(res[c],D[i,2]/np.sqrt(D[i,i]*D[2,2]),atol=1e-8)
    for k,v in r['support'].items():
        for y,s in v['outcomes'].items():assert s['species_pairs']<=v['pairs']
        assert v['direct_profiles']<=v['pairs']
    print('PASS',panel,'global support; fitted models',r['fitted'],'/',r['attempted'],'descriptive summaries',len(r['exploratory']))
b=a['baseline']['result']['receipt'];r=a['recent']['result']['receipt'];j=a['recent_join'];s=a['recent_source']
assert b['single_island_endemic_species']==r['single_island_endemic_species']==17203
assert r['native_links']-b['native_links']==j['additional_pairs']
assert s['complete_scope'] and s['output_rows']>=j['exact_polygon_claims']>=j['native_pairs']>=j['additional_pairs']
assert a['locality']['raw_named_claims']==54418 and a['locality']['addition_pairs']==0
print('PASS source receipts, fixed endemic roster and actual positive-link additions')

if 'canary' in a:
    c=a['canary']['result']['receipt'];j=a['canary_join'];s=a['canary_source']
    assert s['no_shuffled_edges'] and 2*s['actual_site_edges']==s['directed_site_edges']
    assert s['positive_binomial_island_edges']>=j['native_pairs']>=j['additional_pairs']
    assert c['native_links']==r['native_links']+j['additional_pairs'] and c['single_island_endemic_species']==17203
    print('PASS Canary empirical edge accounting, deduplication and endemic carrier')
