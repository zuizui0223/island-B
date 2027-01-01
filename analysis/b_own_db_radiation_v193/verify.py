"""Recompute aggregate regression coefficients, cluster intervals, correlation,
exact slope contrasts, source counts and leave-block-out sign counts."""
import gzip,json,pathlib,numpy as np
from scipy.stats import t
a=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted((pathlib.Path(__file__).parent/'results').glob('replay.gz.part*')))))
def replay(z):
    r=z['result'];m=z['model_moments'];assert len(r['models'])==r['attempted'] and len(m)==r['fitted']
    for k,q in r['models'].items():
        assert (q['status']=='fit')==(k in m)
        if k not in m:continue
        M=m[k];V=np.linalg.inv(M['xx']);B=np.linalg.solve(M['xx'],M['xy'])
        for term,v in q['coefficients'].items():
            j=M['terms'].index(term);b=B[j];assert np.isclose(b,v['beta'],atol=1e-9)
            for c,H in M['meat'].items():
                G=M['clusters'][c];se=np.sqrt(max(0,(V@H@V)[j,j]*G/(G-1)));w=t.ppf(.975,G-1)*se
                assert np.allclose(v[c],[b-w,b+w],atol=1e-8)
    for k,q in r.get('exploratory',{}).items():
        p=z['descriptive_moments'][k]
        for v,M in [(q['all'],p['all'])]+[(x,p['by_block'][b]) for b,x in q['by_block'].items()]:
            n=M['n'];assert n==v['units']
            if n:
                S=np.array(M['sum']);D=np.array(M['cross'])-np.outer(S,S)/n
                assert np.isclose(v['mean'],S[2]/n)
                for j,c in enumerate(['fd_correlation','pool_turnover_correlation']):
                    if v[c] is not None:assert n>=3 and np.isclose(v[c],D[j,2]/np.sqrt(D[j,j]*D[2,2]),atol=1e-8)
    return r
for k in ['previous','updated','reference','decomposition']:
    r=replay(a[k]);print('PASS',k,r['fitted'],'/',r['attempted'],'model replay')
b=a['previous']['result']['receipt'];c=a['updated']['result']['receipt']
assert c['native_links']-b['native_links']==a['combined']['increment_over_v192_1']
assert c['single_island_endemic_species']==b['single_island_endemic_species']==17203
assert c['endemic_observed_links']>=b['endemic_observed_links']
assert a['recent_exact_replay']['same_rows'] and a['recent_exact_replay']['receipt']['additional_pairs']==47
s=a['source'];assert len(s)==2 and all(x['complete_scope'] for x in s)
assert s[1]['output_rows']==19088 and len(s[1]['queries'])==72 and all(q['complete'] for q in s[1]['queries'])
j=a['join'];assert sum(x['output_rows'] for x in s)>=j['exact_polygon_claims']>=j['native_pairs']>=j['additional_pairs']
assert a['combined']['combined_v192_baseline_additions']==j['additional_pairs']+87-a['combined']['inat_canary_duplicate_edges']
r=a['decomposition']['result'];m=r['models']
for k,v in m.items():
    if '/hellinger_excess' not in k or v['status']!='fit':continue
    d=m[k.replace('/hellinger_excess','/hellinger')];s=m[k.replace('/hellinger_excess','/hellinger_same')]
    for f,x in v['coefficients'].items():assert np.isclose(x['beta'],d['coefficients'][f]['beta']-s['coefficients'][f]['beta'],atol=1e-8)
for k,q in r['leave_block_out'].items():
    x=[v['coefficients']['fd']['beta'] for kk,v in m.items() if kk.startswith(k+'/leave_block_') and v['status']=='fit']
    assert len(x)==q['n'] and sum(z>0 for z in x)==q['positive'] and sum(z<0 for z in x)==q['negative']
    if x:assert np.allclose([min(x),max(x)],[q['min'],q['max']])
for k,z in a['rarefied'].items():
    s=z['summary'];n=s['units'];S=np.array(s['sum']);D=np.array(s['cross'])-np.outer(S,S)/n
    assert np.allclose(z['mean'],S/n)
    for i,r in enumerate(z['correlation']):
        for j,x in enumerate(r):
            if x is not None:assert np.isclose(x,D[i,j]/np.sqrt(D[i,i]*D[j,j]),atol=1e-8)
    if k in ['2','3']:assert np.isclose(z['mean'][-1],z['mean'][-3]-z['mean'][-2])
print('PASS source accounting, exact geographic contrast, rarefaction and fixed carrier')
