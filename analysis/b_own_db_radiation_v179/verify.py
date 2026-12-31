"""Independent CI replay of aggregate moments; exact decomposition and contrast tests."""
import gzip,json,pathlib
import numpy as np
from scipy.stats import t
ROOT=pathlib.Path(__file__).parent
def load(P,kind):
    a={}
    for path in sorted(P.glob(kind+'_*.json.gz')):
        with gzip.open(path,'rt') as f:x=json.load(f)
        assert not set(x)&set(a);a.update(x)
    return a
def check(P):
    q=json.loads((P/'receipt.json').read_text());r=load(P,'results');m=load(P,'moments')
    assert set(m)=={k for k,v in r.items() if v['status']=='fit'}
    assert len(m)==q['models']['fitted'] and len(r)==q['models']['attempted']
    if 'panels' in q:
        for prot,n,d,inform in [('range250',2388,188,2030),('range500',3036,255,2560)]:
            x=q['panels'][prot];assert (x['rows'],x['disjoint'],x['informative'])==(n,d,inform)
            assert x['forced_overlap']+inform==n and x['expected_disjoint']>d
    else:
        for prot,n,inform in [('range250',2388,2030),('range500',3036,2560)]:
            assert q['supports'][prot]['projected']['rows']==n
            assert q['supports'][prot]['projected']['informative_rows']==inform
            assert q['supports'][prot]['local']['informative_blocks']==6
        assert not any('/local/' in k and '/common_scope/' not in k for k in m)
        for k in m:
            if not k.endswith('/difference'):continue
            stem=k.rsplit('/',1)[0]
            a,b,c=[m[stem+'/'+y] for y in ['excess_weighted','niche','difference']]
            assert a['n']==b['n']==c['n'] and a['columns']==b['columns']==c['columns']
            assert np.allclose(a['xx'],b['xx']) and np.allclose(a['xx'],c['xx'])
            u=np.array(a['xy'])-np.array(b['xy']);v=np.array(c['xy'])
            # Difference response has been standardized once more, so the cross
            # product is a positive scalar multiple of the component difference.
            factor=(u@v)/(u@u);assert factor>0 and np.allclose(u*factor,v,atol=1e-7)

    checks=0
    for key,z in m.items():
        a=r[key];A=np.array(z['xx']);u=np.array(z['xy']);assert np.allclose(A,A.T)
        L=np.linalg.cholesky(A);b=np.linalg.solve(L.T,np.linalg.solve(L,u));I=np.linalg.solve(A,np.eye(len(b)))
        v=[]
        for tag in ['block','genus','intersection']:
            x=np.array(z['meat'][tag]);g=z['clusters'][tag];assert np.allclose(x,x.T) and np.linalg.eigvalsh(x).min()>-1e-5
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
            assert np.allclose([x,se,x-ci,x+ci,p],[a['coefficients'][k][x] for x in ['beta','se','lower','upper','p']],rtol=1e-6,atol=1e-7),(key,k)
            checks+=5
        assert z['n']==a['n'] and z['pairs']==a['unique_pairs'] and z['disjoint']==a['disjoint']
        assert z['within_pair_fixed_effects'] in [0,z['pairs']]
    for keys in q['decompositions']:
        a,b,c=[m[k] for k in keys];assert a['columns']==b['columns']==c['columns']
        assert a['n']==b['n']==c['n']
        assert np.allclose(a['xx'],b['xx']) and np.allclose(a['xx'],c['xx'])
        assert np.allclose(a['xy'],np.array(b['xy'])+np.array(c['xy']),atol=1e-7)
        for term in a['columns']:
            x,y,z=[r[k]['coefficients'][term]['beta'] for k in keys]
            assert np.isclose(x,y+z,atol=1e-8)
            checks+=1
    for fam,items in q['holm_families'].items():
        ordered=sorted([r[k]['coefficients'][t] for k,t in items],key=lambda c:c['p']);last=0
        for i,c in enumerate(ordered):
            last=max(last,min(1,(len(ordered)-i)*c['p']))
            assert np.isclose(last,c['holm'])
            checks+=1
    print(P.name,'Verified',len(m),'models,',len(q['decompositions']),'exact outcome decompositions and',checks,'numerical fields.')
if __name__=='__main__':
    check(ROOT/'results');check(ROOT/'turnover_results')
