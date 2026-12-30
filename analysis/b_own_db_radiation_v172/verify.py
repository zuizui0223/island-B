"""Independent joint-range enumeration and anonymous result verification."""
import argparse,gzip,itertools,json,pathlib,subprocess
import numpy as np
from scipy.integrate import quad
from scipy.linalg import helmert
from scipy.stats import t
HL=[None,1.,2.,5.,10.,20.,50.,100.,200.]
def trans(t,g,l):
    a=-np.expm1(-(g+l)*t);b=g/(g+l)*a;c=l/(g+l)*a
    return np.array([[1-b,b],[c,1-c]])
def test_ranges(exe):
    rng=np.random.default_rng(172);inp=[];expect=[]
    pa=[-1,0,1,1,2,2];ln=[0,1.2,2.1,1.3,.7,.9];kids={0:[1],1:[2,3],2:[4,5]};leaves=[3,4,5]
    bits=lambda x,i:(x>>i)&1
    for j in range(24):
        masks=[0,0,0]+rng.integers(0,4,3).tolist();unc=j%2;g=.02+(j%3)*.025;l=.03+(j%4)*.02
        P=[trans(x,g/2,l) for x in ln];vals=[];weights=[];edge=np.zeros((6,4,4))
        for xs in itertools.product(range(4),repeat=5):
            s=(0,)+xs
            if not all(s[u]==masks[u] or (unc and masks[u]>0 and (s[u]&masks[u])==masks[u]) for u in leaves):continue
            w=1.
            for u in range(1,6):
                for i in range(2):w*=P[u][bits(s[pa[u]],i),bits(s[u],i)]
            if w==0:continue
            ent=ex=lg=eg=ga=lo=0
            for u in range(1,6):
                a,b=s[pa[u]],s[u];ent+=a==0 and b>0;ex+=a>0 and b==0;gg=(b&~a).bit_count();ll=(a&~b).bit_count()
                ga+=gg;lo+=ll;lg+=gg if a else 0;eg+=gg if not a else 0;edge[u,a,b]+=w
            br=sum(bool(s[u])*(len(ch)-1) for u,ch in kids.items())
            reg=sum(bool(s[u])*max(0,sum(bool(s[v]) for v in ch)-1) for u,ch in kids.items())
            same=sum(bits(s[u],i)*max(0,sum(bits(s[v],i) for v in ch)-1) for u,ch in kids.items() for i in range(2))
            occbr=sum(s[u].bit_count()*(len(ch)-1) for u,ch in kids.items());tips=sum(bool(s[u]) for u in leaves);occ=sum(s[u].bit_count() for u in leaves)
            vals.append([ent,ex,lg,eg,br,reg,same,tips,occ,ga,lo,occbr]);weights.append(w)
        norm=sum(weights);assert norm>0;edge/=norm
        tm=0
        for u in range(1,6):
            def fun(x):
                z=0.;L=trans(x,g/2,l);R=trans(ln[u]-x,g/2,l)
                for a in range(4):
                    for b in range(4):
                        if edge[u,a,b]<=0:continue
                        v=1.
                        for i in range(2):
                            aa,bb=bits(a,i),bits(b,i);v*=L[aa,0]*R[0,bb]/P[u][aa,bb]
                        z+=edge[u,a,b]*(1-v)
                return z
            tm+=quad(fun,0,ln[u],epsabs=1e-12)[0]
        expect.append((np.average(vals,axis=0,weights=weights),tm,np.log(norm)))
        inp.append(f'{j} 6 3 {unc} {g} {l}\n'+''.join(f'{p} {L} {m<<1 if m else (1 if u in leaves else 0)}\n' for u,(p,L,m) in enumerate(zip(pa,ln,masks))))
    q=subprocess.run([str(exe)],input=''.join(inp),text=True,capture_output=True,check=True)
    for line,(a,tm,ll) in zip(q.stdout.splitlines(),expect):
        x=np.array([float(z) for z in line.split()[1:]])
        assert np.allclose(x[[0,1,2,3,4,5,6,7,8,11,12,15]],a,atol=1e-9)
        assert np.isclose(x[13],tm,atol=1e-9) and np.isclose(x[-1],ll,atol=1e-9)
    assert len(q.stdout.splitlines())==len(expect)
def test_cov():
    D=np.array([[0,2,6],[2,0,6],[6,6,0]],float);Y=np.array([1.,2.,3.]);H=helmert(3,full=False);z=H@Y
    for hl in [None,1,10,100]:
        a=0 if hl is None else np.log(2)/hl
        Q=H@(-D/2 if not a else np.expm1(-a*D)/(2*a))@H.T
        v=np.linalg.solve(np.linalg.cholesky(Q),z)
        assert np.isclose(v@v,z@np.linalg.solve(Q,z))
        assert np.isclose(2*np.log(np.diag(np.linalg.cholesky(Q))).sum(),np.linalg.slogdet(Q)[1])
def verify(d):
    test_cov();r=d['range_receipt']
    for source in [r,d['matched_receipt'],d.get('functional_receipt',{})]:
        for k,q in source.items():
            assert np.isclose(q['local_tips'],q['n_species'])
            assert np.isclose(q['local_tips'],q['entry']-q['exit']+q['branch'])
            assert np.isclose(q['expected_occ'],q['gains']-q['losses']+q['occ_branch'])
            assert np.isclose(q['gains'],q['local_gains']+q['external_gains'])
            assert q['observed_multi']<=q['n_species']<=q['observed_occ']<=q['expected_occ']+1e-6
            if 'unknown' not in k:assert np.isclose(q['observed_occ'],q['expected_occ'])
            assert q['regional_split']<=q['branch']+1e-6 and 0<q['local_time']<q['total_time']
    for k in ['range_slow250','range_fast250','range_unknown250','range_full250']:
        for x in ['rows','regions','genera','n_species','endemic_n_matched','observed_occ','observed_multi']:assert r[k][x]==r['range250'][x]
    nf=nt=0
    for panel in d['panels']:
        f=panel['fit']
        if f['status']!='fit':continue
        nf+=1;x=f['predictors'];y=f['responses'];k=len(x);M=np.asarray(f['matrix']);assert M.shape==(k+len(y),)*2 and np.allclose(M,M.T)
        bread=np.linalg.inv(M[:k,:k]);B=bread@M[:k,k:]
        for z in f['tests']:
            names=z['response'].split(' minus ');b=B[:,y.index(names[0])]
            if len(names)==2:b=b-B[:,y.index(names[1])]
            i=x.index(z['predictor']);assert np.isclose(z['beta'],b[i],atol=1e-8)
            C=bread@np.asarray(f['pooled_cov'][z['response']])@bread;var=C[i,i]
            if var>0:
                se=np.sqrt(var);df=f['df'];assert np.isclose(z['se'],se,rtol=1e-7,atol=1e-8)
                assert np.isclose(z['p'],2*t.sf(abs(b[i]/se),df),atol=1e-10)
            else:assert 'p' not in z
            nt+=1
        for typ in (False,True):
            ts=[z for z in f['tests'] if (' minus ' in z['response'])==typ and 'p' in z];h=0
            for j,z in enumerate(sorted(ts,key=lambda z:z['p'])):
                h=max(h,min(1,(len(ts)-j)*z['p']));assert np.isclose(h,z['p_holm_panel'])
    for p in d['profiles']:
        q=p['profile'];a=q['grid'];assert [z['half_life_Ma'] for z in a]==HL
        for z in a:
            dim=z['dimension'];n=z['df'];ss=z['trace']/(n*dim);assert np.isclose(ss,z['sigma2'])
            if ss>0:
                ll=-.5*(dim*z['logdet']+n*dim*(np.log(2*np.pi)+np.log(ss))+z['trace']/ss)
                assert np.isclose(ll,z['loglik'])
        if q['selected']!='unestimable':
            best=max((z for z in a if z['loglik'] is not None),key=lambda z:z['loglik']);assert best['half_life_Ma']==q['half_life']
            assert np.isclose(best['loglik']-a[0]['loglik'],q['gain_vs_BM'])
    print(f'PASS 24 exhaustive multi-area histories and quadrature; {nf} fitted models; {nt} coefficients/contrasts; {len(d["profiles"])} BM/OU profiles.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--exe',type=pathlib.Path,required=True);p.add_argument('--results',type=pathlib.Path);a=p.parse_args();test_ranges(a.exe);test_cov()
    if a.results:verify(json.loads(gzip.decompress(a.results.read_bytes()) if a.results.suffix=='.gz' else a.results.read_bytes()))
    else:print('PASS exact enumeration and BM/OU covariance')
