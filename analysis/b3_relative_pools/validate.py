from base import *
from sample import cols
import json
metrics=pd.read_csv('v25/metrics.csv')
pools=pickle.load(open("v25/pools_private.pkl","rb")); exports=[]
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
        if kind not in ['review','single','wide','genus','external']:continue
        q=df.pivot(index='island',columns='role',values=['S','PD','tip_PD','eligible','mapped','imputed']).loc[b.index]
        def rel(i,n):
            return np.divide(i-n,i+n,out=np.zeros(len(i)),where=i+n>0)
        def col(k,r):return q[k,r].values
        def ratio(k):return rel(col(k,'I'),col(k,'N'))
        s=ratio('S');p=ratio('PD')
        features={'S':s,'PD':p,'both':(s+p)/2,'native':col('PD','N')/100,'introduced':col('PD','I')/100,'direct':ratio('tip_PD'),'coverage':ratio('eligible')}
        if (q['eligible']>0).all().all():features['fraction']=rel(*(col('S',r)/col('eligible',r) for r in ('I','N')))
        if kind in ('review','wide'):
            tab=q.copy();tab.columns=['_'.join(x) for x in q.columns]
            tab['exclusion']=kind;tab['response']=Y;tab['region']=regions;tab['relative_S']=s;tab['relative_PD']=p;tab['scope']=scope;tab['tree']=tree;tab['label']=label or 'base';tab['origin']=origin;exports.append(tab)
        for method in ['purge','block','arch','strict','three']:
            if method=='three' and not label:continue
            if kind not in ('review','wide') and method!='purge':continue
            grouping=np.where(regions=='HAW','HAW',b.to_numpy()) if method=='arch' else b.to_numpy()
            folds=[np.isin(regions,['JAM','MOL','PHI'])] if method=='three' else [grouping==j for j in np.unique(grouping)]
            used=taxa
            if method=='strict':
                used={i:taxa[i]|pools[tree,i,origin,scope,kind,'I']|pools[tree,i,origin,scope,kind,'N'] for i in b.index}
            pred={k:np.zeros(len(b)) for k in [*features,'mean']};fallback=dict.fromkeys(pred,0)
            sizes=[];groups=[];tested=np.zeros(len(b),bool)
            for test in folds:
                train=~test
                if method!='block':
                    forbidden=set().union(*(used[i] for i in b.index[test]))
                    train&=np.array([used[i].isdisjoint(forbidden) for i in b.index])
                if b[train].nunique()<2:continue
                sizes.append(int(train.sum()));groups.append(b[train].nunique())
                assert set(b[train]).isdisjoint(b[test])
                tested|=test
                w=1/b[train].map(b[train].value_counts()).to_numpy()
                avg=np.average(Y[train],weights=w);pred['mean'][test]=avg
                for k,x in features.items():
                    assert np.isfinite(x).all()
                    u=np.average(x[train],weights=w);v=x[train]-u;den=(w*v)@v
                    if den<1e-10:beta=0;fallback[k]+=1
                    else:beta=(w*v)@Y[train]/den
                    pred[k][test]=avg+beta*(x[test]-u)
            def score(v):
                y=Y[tested];x=v[tested];w=weights[tested]
                return [int(np.sum(a)) for a in [(y>0)&(x>0),(y>0)&(x<=0),(y<0)&(x<0),(y<0)&(x>=0)]]+[float(w@((y-x)**2)),float(w.sum())]
            record=dict(scores={k:score(v) for k,v in pred.items()},min_train=min(sizes,default=0),min_groups=min(groups,default=0),fallback=fallback)
            keyname='/'.join([tree,label or 'base',origin,scope,kind,method])
            out[keyname]=record
            if kind in ('review','wide'):
                for j in np.flatnonzero(tested):details.append(dict(panel=keyname,island=b.index[j],region=regions[j],D=Y[j],**{k:v[j] for k,v in pred.items()}))
pd.concat(exports).to_csv('v25/island_pools.csv')
pd.DataFrame(details).to_csv('v25/predictions.csv',index=False)
json.dump(out,open('v25/aggregate.json','w'),separators=(',',':'))
