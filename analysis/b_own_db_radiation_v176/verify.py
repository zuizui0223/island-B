"""CI independent recomputation of pooled coefficients, robust intervals and contrasts."""
import gzip,json,pathlib
import numpy as np
from scipy.stats import t
P=pathlib.Path(__file__).parent/'results'
def gz(p):
    with gzip.open(p,'rt') as f:return json.load(f)
def main():
    r={}; shards=sorted(P.glob('results_[0-9][0-9].json.gz'))
    for path in shards or [P/'results.json.gz']:
        d=gz(path);assert not set(d)&set(r);r.update(d)
    q=json.loads((P/'receipt.json').read_text())
    m={}
    for path in sorted(P.glob('moments_*.json.gz')):
        d=gz(path);assert not set(d)&set(m);m.update(d)
    assert set(m)=={k for k,v in r.items() if v['status']=='fit'}
    assert len(m)==q['models']['fitted']
    n=0
    for key,z in m.items():
        a=r[key];A=np.array(z['xx']);u=np.array(z['xy']);assert np.allclose(A,A.T) and np.linalg.eigvalsh(A).min()>0
        L=np.linalg.cholesky(A);b=np.linalg.solve(L.T,np.linalg.solve(L,u));I=np.linalg.solve(A,np.eye(len(b)))
        v=[]
        for tag in ['block','genus','intersection']:
            x=np.array(z['meat'][tag]);g=z['clusters'][tag];assert np.allclose(x,x.T) and np.linalg.eigvalsh(x).min()>-1e-6
            v.append(I@x@I*g/(g-1)*(z['n']-1)/(z['n']-len(b)))
        V=[v[0],v[1],v[0]+v[1]-v[2]]
        names=z['columns'];contr={k:np.eye(len(b))[i] for i,k in enumerate(names)}
        for k in names:
            if ':' not in k:continue
            f,g=k.split(':')
            for tag,w in [('low',-1),('high',1)]:contr[f+'_slope_at_'+g+'_'+tag]=contr[f]+w*contr[k]
            if f in ['geo_jaccard','disjoint']:
                for tag,w in ([('overlap',0),('nonoverlap',1)] if f=='disjoint' else [('low',-1),('high',1),('overlap',z['geo_z0']),('nonoverlap',z['geo_z1'])]):
                    contr[g+'_slope_at_'+f+'_'+tag]=contr[g]+w*contr[k]
        assert set(contr)==set(a['coefficients'])
        df=min(z['clusters']['block'],z['clusters']['genus'])-1
        for k,c in contr.items():
            x=float(c@b);se=np.sqrt(max(0,*[c@v@c for v in V]));ci=t.ppf(.975,df)*se;p=2*t.sf(abs(x/se),df) if se>0 else 1.
            assert np.allclose([x,se,x-ci,x+ci,p],[a['coefficients'][k][x] for x in ['beta','se','lower','upper','p']],rtol=1e-7,atol=1e-8),(key,k)
            n+=5
        assert z['n']==a['n'] and z['pairs']==a['unique_pairs'] and z['disjoint']==a['disjoint']
    for prot,N,D in [('range250',2388,188),('range500',3036,255)]:
        assert (q['panels'][prot]['total'],q['panels'][prot]['disjoint'])==(N,D)
    # Check every recorded Holm family from reported raw p-values.
    families={}
    for key,v in r.items():
        if v['status']!='fit':continue
        parts=key.split('/')
        for term,c in v['coefficients'].items():
            if 'holm' not in c:continue
            mode=parts[-1]; fd=parts[-2]; prot=parts[0]
            family=(prot,fd,mode,term.split(':')[-1] if mode=='coupling' else term)
            families.setdefault(family,[]).append(c)
    for vals in families.values():
        ordered=sorted(vals,key=lambda c:c['p']);last=0
        for i,c in enumerate(ordered):
            last=max(last,min(1,(len(vals)-i)*c['p']))
            assert np.isclose(last,c['holm']), (last,c)
    print('Verified' ,len(m),'models and',n,'coefficient / interval / contrast checks; fixed v175 pair counts preserved.')
if __name__=='__main__':main()
