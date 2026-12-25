"""Equivalent to v58's statsmodels OLS cluster covariance, with t(G-1)."""
import numpy as np
import pandas as pd
from scipy.stats import t

def cluster_ols(y, X, groups):
    X=np.asarray(X,float); y=np.asarray(y,float); groups=np.asarray(groups)
    n,k=X.shape; G=len(np.unique(groups))
    assert n>k and G>1 and np.isfinite(X).all() and np.isfinite(y).all()
    pinv=np.linalg.pinv(X,rcond=1e-15)
    beta=pinv@y
    residual=y-X@beta
    bread=pinv@pinv.T
    score=np.stack([(X[groups==g]*residual[groups==g,None]).sum(axis=0) for g in np.unique(groups)])
    cov=bread@score.T@score@bread*(G/(G-1))*((n-1)/(n-k))
    se=np.sqrt(np.maximum(np.diag(cov),0))
    margin=t.ppf(.975,G-1)*se
    return beta,beta-margin,beta+margin

def fit(s,y):
    PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4']
    s=s.dropna(subset=[y]+PCS).copy()
    v=['li','la','ln']+PCS
    X=(s[v]-s[v].mean())/s[v].std(ddof=0)
    if s.analysis_regime.nunique()>1:
        X=X.join(pd.get_dummies(s.analysis_regime,drop_first=True).astype(float))
    X.insert(0,'const',1.)
    g=pd.factorize(s.spatial_block)[0]
    assert (g>=0).all()
    b,lo,hi=cluster_ols(100*s[y],X,g)
    j=X.columns.get_loc('li')
    return dict(islands=len(s),blocks=int(g.max()+1),mean_pct=100*s[y].mean(),estimate_pp=b[j],lower=lo[j],upper=hi[j])
