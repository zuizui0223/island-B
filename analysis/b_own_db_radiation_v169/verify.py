"""Verify anonymous aggregate fits, contrasts, two-way cluster SE, Holm, algebra."""
import argparse,gzip,json,pathlib
import numpy as np
from scipy.stats import t
def verify(d):
    seen=set();nfit=nt=na=0;pmap={}
    for p in d['panels']:
        key=(p['panel'],p['protocol'],p['fragment']);assert key not in seen;seen.add(key)
        f=p['fit'];pmap[key]=f['support']
        s=f['support'];assert s['endemic_species_island_rows']<=s['species_island_rows']
        if f['status']!='fit':continue
        nfit+=1;x=f['predictors'];y=f['responses'];k=len(x);M=np.asarray(f['matrix']);assert M.shape==(k+len(y),)*2 and np.allclose(M,M.T)
        bread=np.linalg.inv(M[:k,:k]);B=bread@M[:k,k:]
        for q in f['tests']:
            labels=q['response'].split(' minus ');b=B[:,y.index(labels[0])]
            if len(labels)==2:b=b-B[:,y.index(labels[1])]
            i=x.index(q['predictor']);est=b[i];assert np.isclose(q['beta'],est,atol=1e-8)
            C=bread@np.array(f['pooled_cov'][q['response']])@bread;var=C[i,i]
            if var>0:
                se=np.sqrt(var);df=f['df'];crit=t.ppf(.975,df)
                assert np.isclose(q['se'],se,atol=1e-8)
                assert np.isclose(q['p'],2*t.sf(abs(est/se),df),atol=1e-10)
                assert np.isclose(q['lo'],est-crit*se,atol=1e-8) and np.isclose(q['hi'],est+crit*se,atol=1e-8)
            else:assert 'p' not in q
            nt+=1
        for iscontr in (False,True):
            tt=[b for b in f['tests'] if (' minus ' in b['response'])==iscontr and 'p' in b];h=0
            for i,q in enumerate(sorted(tt,key=lambda v:v['p'])):
                h=max(h,min(1,(len(tt)-i)*q['p']));assert np.isclose(h,q['p_holm_panel'])
        if {'log_absolute','log_relative'}<=set(y):
            sd=f['response_sd'];a=B[:,y.index('log_absolute')]*sd['log_absolute'];r=B[:,y.index('log_relative')]*sd['log_relative']
            if 'log_opportunity' in y:
                o=B[:,y.index('log_opportunity')]*sd['log_opportunity'];assert np.allclose(a-o,r,atol=1e-8);na+=1
            if 'log_opportunity' in x:
                ix=[i for i,k0 in enumerate(x) if k0!='log_opportunity'];assert np.allclose(a[ix],r[ix],atol=1e-8);na+=1
        if 'cv' in f:
            for fold in f['cv']['folds']:
                assert fold['islands']>0 and fold['rows']>=30 and all(len(z)==len(f['cv']['pairs']) for z in fold['gain'].values())
            z=f['deletion'];assert all(0<=v<=z['n'] for v in z['negative_n'])
    for ax in ['coordinate_only','undated']:
        base=pmap[(ax,'v168_joint','frag250')]
        for protocol in ['opportunity_conditioned','v168_joint']:
            for frag in ['frag250','frag500','frag250_4']:assert pmap[ax,protocol,frag]==base
        assert pmap[ax,'exact_log_decomposition','frag250']==base
    assert pmap['coordinate_only','v168_joint','frag250']['islands']==95
    assert pmap['undated','v168_joint','frag250']['species_island_rows']>=10000
    assert pmap['full_ledger','geography_only_all','frag250']['islands']>=380
    print(f'PASS {nfit}/{len(seen)} fitted panels; {nt} coefficient/contrast and uncertainty checks; {na} exact log-opportunity identities.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',required=True,type=pathlib.Path);a=p.parse_args();b=a.results.read_bytes();verify(json.loads(gzip.decompress(b) if a.results.suffix=='.gz' else b))
