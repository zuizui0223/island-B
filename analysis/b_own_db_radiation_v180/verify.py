"""Independent aggregate replay and conditional-null test on synthetic enumerations."""
import json,itertools,pathlib,math,ast
import numpy as np
from scipy.stats import t,binomtest
ROOT=pathlib.Path(__file__).resolve().parent
# Load only the pure numerical functions, not owner data/ingestion imports.
tree=ast.parse((ROOT/'calibrate.py').read_text())
ns={'np':np,'itertools':itertools}
exec(compile(ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in ('alpha','beta','conditional_null')],type_ignores=[]),'pure','exec'),ns)
null=ns['conditional_null'];checked=0
rng=np.random.default_rng(8644)
for _ in range(100):
    g=4;sh=rng.integers(0,g,size=rng.integers(0,4));ex=rng.integers(0,g,size=rng.integers(2,9))
    s=np.bincount(sh,minlength=g);c=np.bincount(ex,minlength=g)
    for x in range(len(ex)+1):
        if len(sh)+min(x,len(ex)-x)<2:continue
        obs=[]
        for ii in itertools.combinations(range(len(ex)),x):
            A=np.bincount(np.r_[sh,ex[list(ii)]].astype(int),minlength=g)
            jj=sorted(set(range(len(ex)))-set(ii));B=np.bincount(np.r_[sh,ex[jj]].astype(int),minlength=g)
            # Independent pair counting across all distinct individuals.
            ma=A.sum();mb=B.sum()
            cross=1-(A*B).sum()/(ma*mb)
            withinA=(ma*ma-(A*A).sum())/(ma*(ma-1))
            withinB=(mb*mb-(B*B).sum())/(mb*(mb-1))
            obs.append(cross-(withinA+withinB)/2)
        assert np.isclose(np.mean(obs),null(s,c,x),atol=1e-12);checked+=1
r=json.loads((ROOT/'results/receipt.json').read_text())
a=json.loads((ROOT/'results/recovery.json').read_text())
assert a['new_local_claims']-a['old_local_claims']==a['added_claims']
assert a['mapped_aggregates']==len(a['sources'])
assert a['new_distinct_island_plant_visitor_edges']<=a['added_claims']
assert r['matched_nonlocal_island_plants']<=r['matched_island_plants']
n=0
ss=json.loads((ROOT/'results/same_study.json').read_text())
for panel,v in ss.items():
    if not v['rows']:continue
    m=v['metrics']
    assert np.isclose(m['beta']['mean']-m['null_beta']['mean'],m['excess_beta']['mean'])
    for k,a in m.items():
        b=a['blocks'];assert b==v['blocks']
        mu=a['sum']/b;assert np.isclose(mu,a['mean'])
        if b>1:
            se=math.sqrt(max(0,(a['sum2']-a['sum']**2/b)/(b-1)/b));assert np.allclose([mu-t.ppf(.975,b-1)*se,mu+t.ppf(.975,b-1)*se],a['ci'])
        if a['positive']+a['negative']:assert np.isclose(binomtest(a['positive'],a['positive']+a['negative']).pvalue,a['sign_p'])
        n+=1
for scale,panels in r['results'].items():
    for panel,v in panels.items():
        for k,m in v['metrics'].items():
            b=m['blocks'];assert b==v['blocks']
            if not b:continue
            mu=m['sum']/b
            assert np.isclose(mu,m['mean'])
            if b>1:
                se=math.sqrt(max(0,(m['sum2']-m['sum']**2/b)/(b-1)/b))
                assert np.allclose([mu-t.ppf(.975,b-1)*se,mu+t.ppf(.975,b-1)*se],m['ci'])
            if m['positive']+m['negative']:
                assert np.isclose(binomtest(m['positive'],m['positive']+m['negative']).pvalue,m['sign_p'])
            n+=1
        if v['rows']:
            m=v['metrics']
            if panel=='matched':
                assert np.isclose(m['local_beta']['mean']-m['sampled_beta']['mean'],m['realization_beta']['mean'])
                assert np.isclose(m['sampled_beta']['mean']-m['all_beta']['mean'],m['plant_sampling_beta']['mean'])
            if panel=='nonlocal':
                assert np.isclose(m['local_non_beta']['mean']-m['projected_non_beta']['mean'],m['realization_beta']['mean'])
            if panel.startswith('same_species'):
                assert np.isclose(m['beta']['mean']-m['null_beta']['mean'],m['excess_beta']['mean'])
    for z,w in [(2,3),(3,5)]:
        assert panels[f'same_species_min{z}']['rows']>=panels[f'same_species_min{w}']['rows']
print(f'PASS {checked} conditional-null enumeration checks, {n} aggregate block estimates and additive contrasts')
