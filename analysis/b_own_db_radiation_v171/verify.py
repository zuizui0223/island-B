"""Independent exact enumeration of toy histories and anonymous moment checks."""
import argparse,gzip,itertools,json,pathlib,subprocess
import numpy as np
from scipy.stats import t
def selftest(exe):
    rng=np.random.default_rng(1171)
    pa=[-1,0,1,1,2,2];length=[0,1,3,2,1,1];k=3
    inp=[];expected=[]
    for j in range(30):
        masks=[0,0,0]+rng.integers(1,8,3).tolist()
        mode=j%2;out=[]
        for sts0 in itertools.product(range(k),repeat=5):
            s=(0,)+sts0
            if not all(masks[u]&(1<<s[u]) for u in [3,4,5]):continue
            edges=[(s[pa[u]],s[u]) for u in range(1,6)]
            changes=sum(a!=b for a,b in edges);entry=sum(a==0 and b>0 for a,b in edges);exit=sum(a>0 and b==0 for a,b in edges);move=sum(a>0 and b>0 and a!=b for a,b in edges)
            br=sum(s[u]>0 for u in [1,2]);reg=sum(s[u]>0 and all(s[v]>0 for v in kids) for u,kids in [(1,[2,3]),(2,[4,5])]);same=sum(s[u]>0 and all(s[v]==s[u] for v in kids) for u,kids in [(1,[2,3]),(2,[4,5])])
            w=1.
            for u,(a,b) in enumerate(edges,1):
                alpha=np.exp(-.05*length[u]);w*=alpha*(a==b)+(1-alpha)*(.5 if b==0 else .25)
            out.append((changes,w,[entry,exit,move,br,reg,same,sum(s[u]>0 for u in [3,4,5]),changes]))
        if mode:ww=np.array([w for _,w,_ in out])
        else:ww=np.array([c==min(z[0] for z in out) for c,_,_ in out],float)
        expected.append(np.average([z[2] for z in out],axis=0,weights=ww))
        inp.append(f'{j} 6 3 {mode} .05\n'+''.join(f'{p} {l} {m}\n' for p,l,m in zip(pa,length,masks)))
    r=subprocess.run([str(exe)],input=''.join(inp),text=True,capture_output=True,check=True)
    vals=np.array([[float(x) for x in line.split()[1:-1]] for line in r.stdout.splitlines()]);assert np.allclose(vals,expected,atol=1e-10)
def verify(d):
    r=d['receipt']['protocols']
    for k,q in r.items():
        assert np.isclose(q['local_tips'],q['entry']-q['exit']+q['branch'])
        assert np.isclose(q['changes'],q['entry']+q['exit']+q['move'])
        assert q['same_split']<=q['regional_split']+1e-7<=q['branch']+1e-6
        assert q['local_tips']<=q['n_species']+1e-6
    for k in ['uncertain250','likelihood250','full250']:
        for x in ['rows','regions','genera','n_species','endemic_n_matched']:assert r[k][x]==r['primary250'][x]
    assert r['uncertain250']['local_tips']<=r['primary250']['local_tips']+1e-7
    nf=nt=0
    for q in d['panels']:
        f=q['fit']
        if f['status']!='fit':continue
        nf+=1;x=f['predictors'];y=f['responses'];k=len(x);M=np.asarray(f['matrix'])
        assert M.shape==(k+len(y),)*2 and np.allclose(M,M.T)
        bread=np.linalg.inv(M[:k,:k]);B=bread@M[:k,k:]
        for z in f['tests']:
            labels=z['response'].split(' minus ');b=B[:,y.index(labels[0])]
            if len(labels)==2:b=b-B[:,y.index(labels[1])]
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
    print(f'PASS thirty exhaustive toy reconstructions; {nf} fitted panels; {nt} aggregate estimates.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--exe',type=pathlib.Path,required=True);p.add_argument('--results',type=pathlib.Path,required=True);a=p.parse_args();selftest(a.exe);verify(json.loads(gzip.decompress(a.results.read_bytes()) if a.results.suffix=='.gz' else a.results.read_bytes()))
