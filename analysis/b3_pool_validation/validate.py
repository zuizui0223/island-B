from base import *
from sample import cols
import json
metrics=pd.read_csv('v24/metrics.csv')
out={};details=[]
for tree in ['ALLMB','ALLOTB']:
 for label,origin in [('','tag'),('','range'),('MA','range')]:
    d=sample(tree,label)
    val=d.groupby(cols+['status']).dist.mean().unstack()
    response=(val.I-val.N).groupby(level=0).mean()
    b=d.groupby('island').block.first().loc[response.index]
    taxa={}
    for i,a in d.groupby('island'):
        pool=set().union(*(gift.get(k,set()) for k in donors[i]))-flor[i]
        taxa[i]=set(map(key,a.species))|{key(y) for y in pool if H[ids[y],a.target.unique()].any()}
    Y=response.to_numpy()
    weights=1/b.map(b.value_counts()).to_numpy()
    regions=np.array([reg[i] for i in b.index])
    for (scope,kind),df in metrics[(metrics.tree==tree)&(metrics.origin==origin)].groupby(['scope','kind']):
        z=df.set_index('island').loc[b.index]
        for name,x in [('PD',z.PD.to_numpy()/100),('S',np.log2(z.S.to_numpy()+1)),('mapped',z.tip_PD.to_numpy()/100)]:
            if not np.isfinite(x).all():continue
            for method in ['block','purge','three_plain','three']:
                if method.startswith('three') and not label:continue
                folds=[np.isin(regions,['JAM','MOL','PHI'])] if method.startswith('three') else [(b==j).to_numpy() for j in b.unique()]
                pred=np.zeros(len(b));null=pred.copy();sizes=[];groups=[];fallback=0
                for test in folds:
                    train=~test
                    if method in ['purge','three']:
                        forbidden=set().union(*(taxa[i] for i in b.index[test]))
                        train&=np.array([taxa[i].isdisjoint(forbidden) for i in b.index])
                    sizes.append(int(train.sum()));groups.append(b[train].nunique())
                    assert train.sum() and set(b[train]).isdisjoint(b[test])
                    w=1/b[train].map(b[train].value_counts()).to_numpy()
                    m=np.average(Y[train],weights=w)
                    u=np.average(x[train],weights=w)
                    v=x[train]-u
                    den=(w*v)@v
                    if den<1e-8 or len(set(b[train]))<2:beta=0.;fallback+=1
                    else:beta=(w*v)@Y[train]/den
                    pred[test]=m+beta*(x[test]-u);null[test]=m
                keep=np.logical_or.reduce(folds)
                def score(p):
                    y=Y[keep];q=p[keep];w=weights[keep]
                    return [int(sum(z)) for z in [(y>0)&(q>0),(y>0)&(q<=0),(y<0)&(q<0),(y<0)&(q>=0)]]+[float(w@((y-q)**2)),float(w.sum())]
                k='/'.join([tree,label or 'base',origin,scope,kind,name,method])
                rec=dict(model=score(pred),baseline=score(null),train=[min(sizes),max(sizes)],min_blocks=min(groups),fallback=fallback)
                if method.startswith('three'):
                    jam=regions=='JAM';asia=np.isin(regions,['MOL','PHI'])
                    rec['gap']=[float(p[jam].mean()-p[asia].mean()) for p in [Y,pred]]
                out[k]=rec
                if kind in ['review','external'] and name=='PD':
                    for j in np.flatnonzero(keep):details.append([k,b.index[j],regions[j],Y[j],pred[j],null[j]])
json.dump(out,open('v24/aggregate.json','w'),separators=(',',':'))
pd.DataFrame(details,columns=['analysis','island','region','observed','prediction','baseline']).to_csv('v24/predictions.csv',index=False)
