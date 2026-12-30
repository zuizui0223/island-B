"""Export only the nuisance-residualized normal equations for tested predictors."""
import argparse,json,pathlib
import numpy as np
def compact(r):
    r['aggregate_format']='Schur complement of weighted genus-demeaned full normal equations, nuisance-residualized cluster score meat. Full nuisance list and condition retained; no row-level records.'
    for q in r['panels']:
        f=q['fit']
        if f['status']!='fit':continue
        if f['condition']>1e4:
            q['fit']={k:f[k] for k in ['support','condition','dropped']};q['fit']['status']='ill-conditioned';continue
        if f['condition']>1e3:f['tier']='exploratory_high_condition'
        x=f['predictors']; y=f['responses']; k=len(x)
        target={s for z in f['tests'] for s in z['weights']}; ix=[i for i,s in enumerate(x) if s in target]; nx=[i for i,s in enumerate(x) if s not in target]
        M=np.asarray(f['matrix']);p=np.eye(k)[ix]
        if nx:
            p[:,nx]=-np.linalg.solve(M[np.ix_(nx,nx)],M[np.ix_(nx,ix)]).T
        Q=np.zeros((len(ix)+len(y), k+len(y)));Q[:len(ix),:k]=p;Q[len(ix):,k:]=np.eye(len(y))
        f['full_predictors']=x;f['predictors']=[x[i] for i in ix]
        f['matrix']=(Q@M@Q.T).tolist()
        f['pooled_cov']={n:(p@np.asarray(C)@p.T).tolist() for n,C in f['pooled_cov'].items()}
    return r
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=pathlib.Path);p.add_argument('output',type=pathlib.Path);a=p.parse_args()
    a.output.write_text(json.dumps(compact(json.loads(a.input.read_text())),allow_nan=False,separators=(',',':')))
