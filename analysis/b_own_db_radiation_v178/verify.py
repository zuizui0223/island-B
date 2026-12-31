"""Independent replay from aggregate moments only; no private records."""
import gzip,json,pathlib
import numpy as np
from scipy.stats import t
P=pathlib.Path(__file__).parent/'results'
def gz(p):
    with gzip.open(p,'rt') as f:return json.load(f)
def main():
    r=gz(P/'results.json.gz')
    q=json.loads((P/'receipt.json').read_text())
    c0=json.loads((P/'contrasts.json').read_text())
    m={}
    for path in sorted(P.glob('moments_*.json.gz')):
        d=gz(path);assert not set(d)&set(m);m.update(d)
    assert set(m)==set(c0)=={k for k,v in r.items() if v['status']=='fit'}
    assert len(m)==q['models']['fitted'] and len(r)==q['models']['attempted']
    assert q['matched']['rank']['native_species']==19
    assert q['expanded']['sources']['ext_rank']['native_species']==21
    assert sum(x['rows'] for x in q['roster'].values())==5424
    for k,v in q['complete_case'].items():
        prot,cohort,nn,mode,co=k.split('/')
        for scope in ['matched','original']:
            a=r[f'{prot}/{cohort}/{nn}/{mode}/{scope}/{co}']
            assert a['n']==v['n'],(k,scope,a['n'],v['n'])
    assert all(v['n']==0 for k,v in q['complete_case'].items() if '/rank/3/' in k)
    assert not any('/3/' in k for k in m)
    n=0
    for key,z in m.items():
        a=r[key];A=np.array(z['xx']);u=np.array(z['xy']);assert np.allclose(A,A.T)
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
        def calc(c):
            x=float(c@b);se=np.sqrt(max(0,*[c@v@c for v in V]));ci=t.ppf(.975,df)*se;p=2*t.sf(abs(x/se),df) if se>0 else 1.
            return [x,se,x-ci,x+ci,p]
        fields=['beta','se','lower','upper','p']
        for k,c in contr.items():
            assert np.allclose(calc(c),[a['coefficients'][k][x] for x in fields],rtol=1e-6,atol=1e-7),(key,k)
            n+=5
        prot,cohort,nn,mode,scope,co=key.split('/')
        ra,gs=(cohort+'_RA',cohort+'_GS') if scope=='matched' else ('assurance_rank','ctx_genetic_selfing')
        c=contr[co+':'+gs]-contr[co+':'+ra]
        assert np.array_equal(c,c0[key]['contrast'])
        assert np.allclose(calc(c),[c0[key][x] for x in fields],rtol=1e-6,atol=1e-7),key
        assert z['n']==a['n'] and z['pairs']==a['unique_pairs'] and z['disjoint']==a['disjoint']
        n+=5
    print('Verified',len(m),'models and',n,'coefficient / interval / direct contrast values; primary matched comparison has no admissible models.')
if __name__=='__main__':main()
