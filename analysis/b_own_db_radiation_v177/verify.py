"""CI independent recomputation of pooled coefficients, robust intervals and contrasts."""
import gzip,json,pathlib
import numpy as np
from scipy.stats import t
P=pathlib.Path(__file__).parent/'results'
def gz(p):
    with gzip.open(p,'rt') as f:return json.load(f)
def main():
    r={}; shards=sorted(P.glob('results_[0-9][0-9][0-9].json.gz'))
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
        assert (q['roster'][prot]['total'],q['roster'][prot]['disjoint'])==(N,D)
    # Check every recorded Holm family from reported raw p-values.
    families={k:[r[key]['coefficients'][term] for key,term in items] for k,items in q['holm_families'].items()}
    for vals in families.values():
        ordered=sorted(vals,key=lambda c:c['p']);last=0
        for i,c in enumerate(ordered):
            last=max(last,min(1,(len(vals)-i)*c['p']))
            assert np.isclose(last,c['holm']), (last,c)
    indicator=json.loads((P/'indicator_contrast.json').read_text())
    for key,z in indicator.items():
        mm=m[key];A=np.array(mm['xx']);L=np.linalg.cholesky(A);b=np.linalg.solve(L.T,np.linalg.solve(L,np.array(mm['xy'])));I=np.linalg.solve(A,np.eye(len(b)));c=np.array(z['contrast']);v=[]
        for tag in ['block','genus','intersection']:
            g=mm['clusters'][tag];v.append(I@np.array(mm['meat'][tag])@I*g/(g-1)*(mm['n']-1)/(mm['n']-len(b)))
        x=float(c@b);se=np.sqrt(max(0,*[c@vv@c for vv in [v[0],v[1],v[0]+v[1]-v[2]]]));df=min(mm['clusters']['genus'],mm['clusters']['block'])-1;ci=t.ppf(.975,df)*se
        assert np.allclose([x,se,x-ci,x+ci,2*t.sf(abs(x/se),df)],[z[f] for f in ['beta','se','lower','upper','p']],atol=1e-8,rtol=1e-7)
        assert z['n']==mm['n'] and z['pairs']==mm['pairs'];n+=5
    ordered=sorted(indicator.values(),key=lambda c:c['p']);last=0
    for i,c in enumerate(ordered):
        last=max(last,min(1,(len(ordered)-i)*c['p']));assert np.isclose(last,c['holm'])
    community=gz(P/'community_path.json.gz')
    for key,m0 in community['moments'].items():
        a=community['results'][key];A=np.array(m0['xx']);u=np.array(m0['xy'])
        L=np.linalg.cholesky(A);b=np.linalg.solve(L.T,np.linalg.solve(L,u));I=np.linalg.solve(A,np.eye(len(b)))
        g=m0['blocks'];v=I@np.array(m0['meat'])@I*g/(g-1)*(m0['n']-1)/(m0['n']-len(b))
        se=np.sqrt(np.maximum(np.diag(v),0));crit=t.ppf(.975,g-1)
        for j,term in enumerate(m0['cols']):
            z=[b[j],se[j],b[j]-crit*se[j],b[j]+crit*se[j],2*t.sf(abs(b[j]/se[j]),g-1) if se[j]>0 else 1.]
            assert np.allclose(z,[a['coefficients'][term][x] for x in ['beta','se','lower','upper','p']],atol=1e-8,rtol=1e-7)
            n+=5
    print('Verified community path models',len(community['moments']))
    print('Verified'  ,len(m),'models and',n,'coefficient / interval / contrast checks; fixed v176 pair counts preserved.')
if __name__=='__main__':main()
