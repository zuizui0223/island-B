"""Independently recalculate all published aggregate estimates and directional tests."""
import argparse,gzip,json
import numpy as np
from scipy.stats import t

def near(a,b):
    np.testing.assert_allclose(a,b,rtol=2e-6,atol=2e-8)

def check_holm(tests):
    for family in {q['family'] for q in tests}:
        z=sorted([q for q in tests if q['family']==family and 'p' in q],key=lambda q:q['p'])
        h=0.
        for i,q in enumerate(z):
            h=max(h,min(1.,(len(z)-i)*q['p']));near(h,q['p_holm'])

def check(f):
    if f['status']!='fit':return 0
    x,y=f['predictors'],f['responses']; k=len(x);M=np.asarray(f['matrix']);near(M,M.T)
    B=np.linalg.solve(M[:k,:k],M[:k,k:]);I=np.linalg.inv(M[:k,:k]);df=f['df'];assert df>=7
    labels={s:np.eye(len(y))[i] for i,s in enumerate(y)}
    for a,b in f['pairs']:labels[a+' minus '+b]=labels[a]-labels[b]
    for q in f['tests']:
        u=np.array([q['weights'].get(s,0) for s in x]);a=B@labels[q['response']]
        if 'regime' in q:
            g=f['regimes'][q['regime']];assert g['rows']>=g['regions']>=0
            s=f['predictor_sd'];A,D=g['A'],g['D']; expected={'within_fragment':1,'F_x_A':A/s['F_x_A'],'F_x_D':D/s['F_x_D'],'F_x_A_x_D':A*D/s['F_x_A_x_D']}
            near(u,[expected.get(n,0) for n in x])
        else:near(u,[float(n==q['test']) for n in x])
        beta=u@a;near(beta,q['beta']);C=np.array(f['pooled_cov'][q['response']]);near(C,C.T)
        var=u@I@C@I@u
        if var>0:
            se=np.sqrt(var);near(se,q['se']);near(2*t.sf(abs(beta/se),df),q['p']);near([beta-t.ppf(.975,df)*se,beta+t.ppf(.975,df)*se],[q['lo'],q['hi']])
        else:assert 'p' not in q
    check_holm(f['tests']);look={(a['test'],a['response']):a for a in f['tests']}
    for q in f['joint']:
        m=look[q['test'],'movement_rate'];s=look[q['test'],'split_rate'];p1=t.cdf(m['beta']/m['se'],df);p2=t.sf(s['beta']/s['se'],df)
        near([m['beta'],s['beta'],p1,p2,max(p1,p2)],[q['movement_beta'],q['split_beta'],q['p_suppression'],q['p_promotion'],q['p']])
    check_holm(f['joint'])
    if 'held' in f:
        assert len(f['held']['folds'])<=5
        for q in f['held']['folds']:
            a=np.array(q['full_mse']);b=np.array(q['without_fragment_moderation_mse']);assert np.min(a)>=0 and np.min(b)>=0;near(b-a,q['gain'])
    return len(f['tests'])+len(f['joint'])

def synthetic():
    # Negative movement and negative split can make a positive contrast but
    # cannot pass the joint directional hypothesis.
    m,s,se,df=-.4,-.1,.05,30
    assert s-m>0 and max(t.cdf(m/se,df),t.sf(s/se,df))>.95
    assert max(t.cdf(m/se,df),t.sf(-s/se,df))<.05
    x=np.array([1.,-.2,.3,-.1]); A,D=1,-1
    def f(F):return x[0]*F+x[1]*F*A+x[2]*F*D+x[3]*F*A*D
    near((f(1e-4)-f(-1e-4))/2e-4,x@[1,A,D,A*D])

def main():
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);a=p.parse_args();synthetic()
    with gzip.open(a.results,'rt') as h:r=json.load(h)
    assert len(r['panels'])>30
    n=sum(check(q['fit']) for q in r['panels'])
    assert n>1000
    print(f"Verified {len(r['panels'])} panels, {n} aggregate tests, Holm, directional intersection-union, simple slopes and held-out losses. Owner input replay is separate.")
if __name__=='__main__':main()
