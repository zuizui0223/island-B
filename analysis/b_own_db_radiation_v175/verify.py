"""Replay aggregate models independently on GitHub Actions; owner rows absent."""
import gzip,json,pathlib
import numpy as np
from scipy.stats import t
P=pathlib.Path(__file__).parent/'results'
def load(f):
    with gzip.open(f,'rt') as r:return json.load(r)
def main():
    receipt=json.loads((P/'receipt.json').read_text());r=load(P/'results.json.gz')
    m={}
    for f in sorted(P.glob('moments_*.json.gz')):
        z=load(f);assert not set(z)&set(m);m.update(z)
    assert set(m)==set(r)
    n=0
    for k,a in m.items():
        b=r[k];names=a['columns'];X=np.array(a['xx']);Y=np.array(a['xy'])
        assert a['n']==b['n'] and a['disjoint']==b['disjoint'] and a['pairs']==b['pairs']
        assert np.allclose(X,X.T) and np.linalg.eigvalsh(X).min()>0
        L=np.linalg.cholesky(X);coef=np.linalg.solve(L.T,np.linalg.solve(L,Y));I=np.linalg.solve(X,np.eye(len(names)))
        cov=[]
        for tag in ['block','genus','intersection']:
            meat=np.array(a['meat'][tag]);assert np.allclose(meat,meat.T) and np.linalg.eigvalsh(meat).min()>-1e-6
            g=a['clusters'][tag];cov.append(I@meat@I.T*g/(g-1)*(a['n']-1)/(a['n']-len(names)))
        se=np.sqrt(np.maximum.reduce([np.diag(cov[0]),np.diag(cov[1]),np.diag(cov[0]+cov[1]-cov[2])]))
        df=min(a['clusters']['block'],a['clusters']['genus'])-1;q=t.ppf(.975,df)
        for j,c in enumerate(names):
            p=2*t.sf(abs(coef[j]/se[j]),df) if se[j]>0 else 1.
            got=[coef[j],se[j],coef[j]-q*se[j],coef[j]+q*se[j],p]
            expected=[b['coefficients'][c][x] for x in ['beta','se','lower','upper','p']]
            assert np.allclose(got,expected,rtol=1e-7,atol=1e-8),(k,c)
            n+=5
    for p,N,D,C,CD,U,UD in [('range250',2388,188,445,16,534,18),('range500',3036,255,679,25,807,29)]:
        a=receipt['panels'][p];assert (a['total'],a['disjoint'])==(N,D)
        assert (a['axes']['climate500']['rows'],a['axes']['climate500']['disjoint'])==(C,CD)
        assert (a['axes']['climate_union']['rows'],a['axes']['climate_union']['disjoint'])==(U,UD)
        assert a['axes']['availability_actual']==a['axes']['availability_island_mean']==a['axes']['availability_residual']
    # Independent Holm replay; only tested members of each specified family.
    axes=['climate_union','elevation_union','height_max','seed_mass_mean','SLA_mean','structural_all']
    for p in ['range250','range500']:
        for mode in ['BM','OU10','raw_age']:
            for term in ['disjoint','disjoint:logage']:
                q=sorted((r[k]['coefficients'][term]['p'],k) for ax in axes if (k:=f'{p}/{ax}/{mode}') in r and term in r[k]['coefficients'])
                last=0
                for j,(pv,k) in enumerate(q):
                    last=max(last,min(1,(len(q)-j)*pv));assert abs(last-r[k]['coefficients'][term]['holm'])<1e-10;n+=1
    print(f'Verified {len(m)} pooled-moment models and {n} coefficient/interval/Holm checks; baseline counts exactly match v174.')
if __name__=='__main__':main()
