"""Direct Fabaceae x morphological redundancy contrast; common-scale two-stage PGLS."""
import numpy as np,pandas as pd
from scipy.stats import t
def matrix(d,controls,center=None,scale=None):
    z=d.red.to_numpy(float);center=z.mean() if center is None else center;scale=z.std() if scale is None else scale
    if scale<1e-10:return None
    z=(z-center)/scale;f=d.family.str.lower().eq('fabaceae').to_numpy(float)
    xs=[np.ones(len(d)),z,f,z*f]
    for k in controls:
        v=np.log1p(d.nbee.to_numpy(float)) if k=='nbee' else d[k].to_numpy(float)
        if v.std()<1e-10:return None
        v=(v-v.mean())/v.std();xs.append(v)
        if k=='symmetry':xs.append(v*z)
    return np.column_stack(xs),center,scale
def model(y,X,C,lam):
    V=lam*C+(1-lam)*np.eye(len(y));L=np.linalg.cholesky(V)
    A=np.linalg.solve(L,X);b=np.linalg.solve(L,y);D=np.linalg.inv(A.T@A)
    beta=D@A.T@b;df=len(y)-X.shape[1];s2=np.sum((b-A@beta)**2)/df
    cov=D*s2
    def ci(k):
        v=float(k@beta);se=float(np.sqrt(max(0,k@cov@k)));q=t.ppf(.975,df)
        return {'beta':v,'ci95':[v-q*se,v+q*se]}
    e=np.eye(X.shape[1]);return {'other':ci(e[1]),'fabaceae':ci(e[1]+e[3]),'difference_fab_minus_other':ci(e[3])}
def contrast(x,C,controls,null=None):
    f=x.family.str.lower().eq('fabaceae');n=int(f.sum());m=len(x)-n
    out={'species_fab':n,'species_other':m,'genera_fab':int(x[f].genus.nunique()),'genera_other':int(x[~f].genus.nunique()),'other_families':int(x[~f].family.nunique())}
    if n<8 or m<12 or out['genera_fab']<5 or out['genera_other']<6 or out['other_families']<3:
        return dict(out,status='insufficient_group_support')
    if x[f].red.std()<1e-8 or x[~f].red.std()<1e-8:return dict(out,status='insufficient_within_group_variation')
    if 'auto' in controls and any(x[f==g].auto.nunique()<2 for g in [True,False]):return dict(out,status='selfing_balance')
    v=matrix(x,controls)
    if v is None:return dict(out,status='constant_control')
    X,center,scale=v;y=x.score.to_numpy(float)
    if len(x)-X.shape[1]<8 or np.linalg.matrix_rank(X)<X.shape[1] or np.linalg.cond(X)>30:return dict(out,status='rank_or_df')
    out['status']='fit';out['models']={str(l):model(y,X,C,l) for l in [0,.5,.9]}
    out['red_sd']=float(scale)
    out['group_red_range']={'fab':[float(x[f].red.min()),float(x[f].red.max())],'other':[float(x[~f].red.min()),float(x[~f].red.max())]}
    for label,grp in [('genus',x.genus),('other_family',x.family.where(~f,'__FAB__'))]:
        vals=[]
        for g in sorted(grp.unique()):
            if g=='__FAB__':continue
            keep=grp.ne(g).to_numpy();a=X[keep]
            if np.linalg.matrix_rank(a)<X.shape[1] or len(a)-X.shape[1]<8:continue
            vals.append(model(y[keep],a,C[np.ix_(keep,keep)],.5)['difference_fab_minus_other']['beta'])
        out[label+'_loo_n']=len(vals);out[label+'_loo_range']=[min(vals),max(vals)] if vals else None
    if null is not None:
        vals=[]
        for v in null.T:
            q=x.copy();q['red']=v;u=matrix(q,controls,center,scale)
            if u is None:continue
            a=u[0]
            if np.linalg.matrix_rank(a)<a.shape[1] or np.linalg.cond(a)>30:continue
            vals.append(model(y,a,C,.5)['difference_fab_minus_other']['beta'])
        out['bee_null_valid']=len(vals);obs=out['models']['0.5']['difference_fab_minus_other']['beta']
        out['bee_null_p']=(1+int(np.sum(np.abs(vals)>=abs(obs))))/(1+len(vals)) if len(vals)==null.shape[1] else None
    return out
def compare(q,C0,nd,pools,stage1):
    results={}
    for name,controls in [('unadjusted',[]),('richness',['nbee']),('distance',['nbee','distance']),('distance_bilateral',['nbee','distance']),('distance_symmetry',['nbee','distance','symmetry']),('distance_auto',['nbee','distance','auto'])]:
        x=q.dropna(subset=['family','red','score']+controls).copy()
        if name=='distance_bilateral':x=x[x.symmetry.eq(1)]
        if name=='distance_symmetry':x=x[x.symmetry.isin([0,1])]
        C=C0.loc[x.index,x.index].to_numpy(float)
        nn=nd.loc[x.index].filter(regex='^n[0-9]+$').to_numpy(float) if len(x) else None
        r=contrast(x,C,controls,nn)
        if r['status']=='fit' and name=='distance':
            X,_,_=matrix(x,controls);blocks=sorted(set().union(*(set(pools[p][0].spatial_block) for p in x.index)))
            vals=[]
            for block in blocks:
                slopes=[]
                for p in x.index:
                    hh,yy=pools[p];m=hh.spatial_block.ne(block).to_numpy();slopes.append(stage1(hh[m],yy[m]))
                if np.isfinite(slopes).all():vals.append(model(np.array(slopes),X,C,.5)['difference_fab_minus_other']['beta'])
            r['block_loo_n']=len(vals);r['block_loo_total']=len(blocks);r['block_loo_range']=[min(vals),max(vals)] if vals else None
        results[name]=r
    return results
def fixture():
    rng=np.random.default_rng(51);n=40;f=np.repeat([0,1],20);z=rng.normal(size=n)
    q=pd.DataFrame({'red':z,'score':.1*z+.3*z*f+rng.normal(0,.02,n),'family':['Fabaceae' if i else ['A','B','C'][j%3] for j,i in enumerate(f)],'genus':['g'+str(j) for j in range(n)]})
    v=contrast(q,np.eye(n),[]);assert v['status']=='fit' and v['models']['0.5']['difference_fab_minus_other']['beta']>0
if __name__=='__main__':fixture()
