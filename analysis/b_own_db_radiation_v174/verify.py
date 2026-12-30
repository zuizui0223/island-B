"""Exhaustive joint range and independent macro regression verification."""
import argparse,gzip,itertools,json,pathlib,subprocess,importlib.util
import numpy as np
from scipy.integrate import quad
ROOT=pathlib.Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('v173verify',ROOT/'b_own_db_radiation_v173/verify.py');v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
def T(t,g,l):
    d=-np.expm1(-(g+l)*t);a=g/(g+l)*d;b=l/(g+l)*d
    return np.array([[1-a,a],[b,1-b]])
def test_ranges(exe):
    rng=np.random.default_rng(174);jobs=[];answers=[]
    for j in range(24):
        # Include rooted polytomies, binary and unary nodes and three-area states.
        pa=[-1,0,1,1,2,2] if j%3==0 else [-1,0,1,1,1,2,2] if j%3==1 else [-1,0,1,1]
        n=len(pa);kids=[[u for u in range(1,n) if pa[u]==x] for x in range(n)]
        leaves=[u for u in range(n) if not kids[u]]
        k=3 if j%3==2 else 2
        ln=[0]+rng.uniform(.15,2.5,n-1).tolist();mask=[0]*n
        for u in leaves:mask[u]=int(rng.integers(0,1<<k))
        g=.03+.02*(j%3);l=.05+.015*(j%4);unc=j%2
        P=[T(t,g/k,l) for t in ln];edge=np.zeros((n,1<<k,1<<k));vals=[];ww=[]
        for states in itertools.product(range(1<<k),repeat=n-1):
            s=(0,)+states
            if not all(s[u]==mask[u] or (unc and mask[u]>0 and s[u]&mask[u]==mask[u]) for u in leaves):continue
            w=1.
            for u in range(1,n):
                for i in range(k):w*=P[u][(s[pa[u]]>>i)&1,(s[u]>>i)&1]
            if w==0:continue
            for u in range(1,n):edge[u,s[pa[u]],s[u]]+=w
            b=o=d=sa=da=ss=sd=poly=0
            for u,ch in enumerate(kids):
                if len(ch)<2 or not s[u]:continue
                if len(ch)>2:poly+=max(0,sum(bool(s[c]) for c in ch)-1);continue
                a,c=s[ch[0]],s[ch[1]]
                if not a or not c:continue
                b+=1;o+=bool(a&c);d+=not bool(a&c);sa+=bool(a&c&s[u]);da+=not bool(a&c) and bool(a&s[u]) and bool(c&s[u])
                ss+=s[u]==a==c and a.bit_count()==1
                sd+=a==c and a.bit_count()==1 and bool(a&s[u])
            vals.append([b,o,d,sa,da,ss,sd,poly]);ww.append(w)
        norm=sum(ww);assert norm>0;edge/=norm;mt=0
        for u in range(1,n):
            def integrand(x):
                L=T(x,g/k,l);R=T(ln[u]-x,g/k,l);v0=0.
                for a,b in zip(*np.nonzero(edge[u])):
                    for mid in range(1<<k):
                        if mid.bit_count()<2:continue
                        p=1.
                        for i in range(k):
                            aa,bb,cc=(a>>i)&1,(b>>i)&1,(mid>>i)&1
                            p*=L[aa,cc]*R[cc,bb]/P[u][aa,bb]
                        v0+=edge[u,a,b]*p
                return v0
            mt+=quad(integrand,0,ln[u],epsabs=1e-10)[0]
        answers.append([*np.average(vals,axis=0,weights=ww),mt,sum(len(ch)==2 for ch in kids),sum(len(ch)>2 for ch in kids)])
        jobs.append(f'{j} {n} {k+1} {unc} {g} {l}\n'+''.join(f'{a} {L} {m<<1 if m else (1 if u in leaves else 0)}\n' for u,(a,L,m) in enumerate(zip(pa,ln,mask))))
    r=subprocess.run([str(exe)],input=''.join(jobs),text=True,capture_output=True,check=True)
    assert len(r.stdout.splitlines())==len(answers)
    for line,b in zip(r.stdout.splitlines(),answers):
        a=np.array([float(x) for x in line.split()]);np.testing.assert_allclose(a[-11:],b,rtol=1e-8,atol=1e-9)
    print('PASS 24 exhaustive binary/polytomy joint histories, strict subset and multi-area lineage exposure.')
def test_pair_diffusion():
    # For two tips with stationary OU, covariance of difference equals
    # 2*C(0)-2*C(d) per diffusion unit. BM contrast variance is d.
    alpha=np.log(2)/10
    for d in [.01,1.,10.,100.]:
        C=np.array([[1.,np.exp(-alpha*d)],[np.exp(-alpha*d),1.]])/(2*alpha)
        u=np.array([1.,-1.])
        v.near(u@C@u,-np.expm1(-alpha*d)/alpha)
    v.near(-np.expm1(-1e-10*10)/1e-10,10.)
def test_observed():
    from observed import classify
    # one co-present and one disjoint local sister pair, the latter younger
    q=classify([-1,0,0,1,1,2,2],[0,1,1,2,2,1,1],[0,0,0,2,2,2,4])
    assert q==[(3,4,True,True,4),(5,6,False,False,2)]
    # outside-tip mask doesn't count as local island and can't erase observed presence.
    a=classify([-1,0,0],[0,1,1],[0,1,3]);assert not a
    a=classify([-1,0,0],[0,1,1],[0,3,2]);assert a[0][2] and a[0][3]
def verify_results(z):
    for source,prot in z['replay'].items():
        for p,q in prot.items():
            v.near(q['regional_split'],q['binary_split']+q['polytomy_split']);v.near(q['binary_split'],q['overlap_split']+q['disjoint_split'])
            assert 0<=q['strict_single_same']<=q['same_singleton_daughters']<=q['same_ancestral']<=q['overlap_split']+1e-7
            assert 0<=q['disjoint_retained']<=q['disjoint_split']+1e-7
            assert 0<=q['multi_time']<=q['local_time']<=q['total_time']
    for source,prot in z.get('observed_tip_receipt',{}).items():
        for key,q in prot.items():
            a,b=q['all'],q['recent']
            for tag in ('n','overlap','disjoint','strict'):assert 0<=b[tag]<=a[tag]
            for row in [a,b]:
                assert row['overlap']+row['disjoint']==row['n'] and row['strict']<=row['overlap']
    for prot,q in z.get('pair_niche_receipt',{}).items():
        for name,a in q['axes'].items():
            assert a['disjoint']<=a['rows']<=q['total_pairs'] and a['unique_pairs']<=a['rows']
    n=sum(v.check(q['fit']) for q in z['panels'])
    assert n>1000
    print(f'PASS {len(z["panels"])} panels, {n} independent macro tests and same-carrier partition identities.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--exe',type=pathlib.Path,required=True);p.add_argument('--results',type=pathlib.Path);a=p.parse_args();test_ranges(a.exe);test_observed();test_pair_diffusion()
    if a.results:
        with gzip.open(a.results,'rt') as h:verify_results(json.load(h))
