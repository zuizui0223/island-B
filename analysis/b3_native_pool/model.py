from sample import *
from independent import make
import numpy as np,itertools
metrics=pd.read_csv('v23/island_metrics.csv')
regional=[]
def run(t,label,origin,scope,variant,d):
 r=metrics.query('tree==@t and origin==@origin and scope==@scope').set_index('island')
 d=d.reset_index(drop=True)
 D,b=joint(d,cols,'linked')
 w=1/b.map(b.value_counts()).values
 r=r.loc[b.index]
 c=d.copy()
 c['dist']=d.dist-d.status.eq('I')*np.average(D[0],weights=w)
 Dc,bc=joint(c,cols,'linked')
 assert bc.equals(b)
 hold=r.region.isin(['JAM','MOL','PHI']).values
 assert variant or hold.sum()==(3 if label else 1)
 if label and not variant:
    for i in np.where(hold)[0]:
        row=r.iloc[i]
        regional.append(dict(tree=t,region=row.region,scope=scope,S=row.richness,mapped=row.mapped,PD=row.PD,MPD=row.MPD,expected_PD=row.expected_PD,D=D[0,i]))
 def tails(x):return [len(x),int(sum(abs(x)>=abs(x[0])-1e-8))]
 for what in ['S','PD','direct','joint','gap_adj']:
    if variant and what not in ['S','PD']:continue
    if scope=='all' and what in ['gap_adj','joint']:continue
    if scope=='broad' and what=='gap_adj':continue
    key='/'.join([t,label or 'base',origin,scope,what+variant])
    x=np.log2(1+r.richness.values)
    pdx=r.expected_PD.values/100
    if what=='direct':pdx=r.PD.values/100
    if what in ['PD','direct','joint']:x=pdx
    X=np.stack([np.ones(len(w)),x]+([np.log2(1+r.richness.values)] if what=='joint' else [np.log2(1+r.gaps.values)] if what=='gap_adj' else []),1)
    def fit(sel):
        xx=X[sel];ww=w[sel]
        if not np.isfinite(xx).all() or np.linalg.matrix_rank(xx)<xx.shape[1] or np.linalg.cond(xx)>1e5:return
        mat=(xx.T*ww)@xx
        L=np.linalg.solve(mat,xx.T*ww)
        return L@D[:,sel].T,mat,(xx.T*ww)@D[0,sel],L@Dc[:,sel].T
    fitall=fit(np.ones(len(w),bool))
    if fitall is None:continue
    co,mat,rhs,off=fitall
    assert abs(co[1,0]-off[1,0])<1e-7
    checks=[fit((b!=j).values) for j in b.unique()]
    if any(q is None for q in checks):continue
    loo=[q[0][1,0] for q in checks]
    def cv(X,train,test):
        if np.linalg.matrix_rank(X[train])<X.shape[1] or np.linalg.cond(X[train])>1e5:return None
        coef=np.linalg.lstsq(X[train]*np.sqrt(w[train,None]),D[0,train]*np.sqrt(w[train]),rcond=None)[0]
        return X[test]@coef
    def rmse(X):
        loss=[]
        for j in b.unique():
            test=(b==j).values
            pred=cv(X,~test,test)
            if pred is None:return
            loss.append(np.mean((pred-D[0,test])**2))
        return float(np.sqrt(np.mean(loss)))
    base=X[:,[j for j in range(X.shape[1]) if j!=1]]
    side=None; training=None
    if label and not variant and what in ['S','PD','direct','joint','gap_adj']:
        y=cv(X,~hold,hold)
        if y is not None:
            jam=r.region.values[hold]=='JAM'
            truth=D[0,hold]
            _,mm,rr,_=fit(~hold)
            training=[mm.tolist(),rr.tolist(),(X[hold][jam].mean(0)-X[hold][~jam].mean(0)).tolist()]
            side=[float(truth[jam].mean()-truth[~jam].mean()),float(y[jam].mean()-y[~jam].mean()),int(sum((x[hold]<x[~hold].min())|(x[hold]>x[~hold].max())))]
    perm=None
    if variant.startswith('_sep'):
        g=np.array([[x[b==j].mean(),D[0,b==j].mean()] for j in b.unique()])
        xc=g[:,0]-g[:,0].mean()
        slopes=np.array(list(itertools.permutations(g[:,1])))@xc/(xc@xc)
        perm=[float(slopes[0]),*tails(slopes)]
    out[key]=dict(training=training,n=len(w),blocks=b.nunique(),cells=d.groupby(cols).ngroups,matrix=mat.tolist(),rhs=rhs.tolist(),beta=co[1,0],linked=tails(co[1]),offset=tails(off[1]),loo=[min(loo),max(loo)],rmse=[rmse(base),rmse(X)],held=side,perm=perm)
for t in ['ALLMB','ALLOTB']:
 for label in ['','MA']:
    d=sample(t,label).reset_index(drop=True)
    for origin in (['range'] if label else ['tag','range']):
        for scope in ['all','exclude','broad','target']:run(t,label,origin,scope,'',d)
    for mode in (['range'] if label else ['tag']):
        p=metrics.query("tree==@t and origin==@mode and scope=='exclude' and mapped==richness")
        dd=d[d.island.isin(p.island)]
        if dd.island.nunique()>=4:run(t,label,mode,'exclude','_complete',dd)
    for j,u in enumerate(make(d,True)):
        run(t,label,'range' if label else 'tag','exclude','_sep'+str(j+1),u)
pd.DataFrame(regional).to_csv('v23/focal.csv',index=False)
json.dump(out,open('v23/aggregate.json','w'),indent=1)
