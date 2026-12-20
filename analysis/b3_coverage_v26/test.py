from base import *
from sample import cols
import json
m,syn,w=pickle.load(open("v26/m_private.pkl","rb"))
counts=pd.read_csv('v26/counts.csv')
poolsets=pickle.load(open("v26/sets.pkl","rb"))
B=10000
agg={};rows=[]
names=pd.read_csv('map_private.csv').query('iou>.8').set_index('island').name.to_dict()
def rel(a,b):return np.divide(a-b,a+b,out=np.zeros_like(a,dtype=float),where=a+b>0)
def fit(x,y,b,taxa,method,regions):
    grouping=np.where(regions=='HAW','HAW',b) if method=='arch' else b
    tests=[np.isin(regions,['JAM','PHI','MOL'])] if method=='three' else [grouping==k for k in np.unique(grouping)]
    pred=np.full(x.shape,np.nan);sizes=[]
    for test in tests:
        forbidden=set().union(*(taxa[j] for j in np.flatnonzero(test)))
        train=~test&np.array([t.isdisjoint(forbidden) for t in taxa])
        if len(set(b[train]))<2:continue
        sizes.append(int(train.sum()))
        assert not set(b[train])&set(b[test])
        wt=np.array([1/(b[train]==k).sum() for k in b[train]])
        wt/=wt.sum()
        avg=wt@y[train]
        u=(x[:,train]*wt).sum(1,keepdims=True)
        v=x[:,train]-u
        den=(wt*v*v).sum(1,keepdims=True)
        beta=np.divide((v*wt*(y[train]-avg)).sum(1,keepdims=True),den,out=np.zeros_like(u),where=den>1e-10)
        pred[:,test]=avg+beta*(x[:,test]-u)
    return pred,min(sizes,default=0)
for tree in ['ALLMB','ALLOTB']:
 for label,mode in [('','tag'),('','prior'),('','range'),('','noGRIIS'),('MA','range')]:
    d=sample(tree,label)
    val=d.groupby(cols+['status']).dist.mean().unstack()
    response=(val.I-val.N).groupby(level=0).mean()
    ix=response.index;y=response.to_numpy();b=d.groupby('island').block.first().loc[ix].values
    regions=np.array([reg[i] for i in ix]);taxa=[]
    for i in ix:
        a=d[d.island==i];p=set().union(*(gift.get(k,set()) for k in donors[i]))-flor[i]
        taxa.append(set(map(key,a.species))|{key(s) for s in p if H[ids[s],a.target.unique()].any()})
    for scope,typ in [('gaps','review'),('target','review'),('gaps','ledger')]:
        q=counts.query('scope==@scope and mode==@mode and trait==@typ').pivot(index='island',columns='role',values=['total','known','S']).loc[ix]
        n,k,s=[q[a][['I','N']].values.astype(int) for a in ['total','known','S']]
        assert (n>=k).all() and (k>=s).all() and (k>0).all()
        c=k/n;rate=c.min(1,keepdims=True)
        rng=np.random.default_rng(20261220)
        target=np.minimum(k,np.floor(n*rate+rng.random((B,len(ix),2))).astype(int))
        assert np.max(abs(target.mean(0)/n-rate))<.001
        sampled=rng.hypergeometric(s,k-s,target)
        raw=rel(*s.T)[None,:];equal=rel(sampled[:,:,0],sampled[:,:,1])
        expected=rel(*(s*rate/c).T)[None,:]
        size=rel(*n.T)[None,:]
        for method in ['purge','arch','strict']+(['three'] if label else []):
            if method!='purge' and (mode not in ['tag','range'] or scope!='gaps' or typ!='review'):continue
            used=taxa if method!='strict' else [t|poolsets[i,'I',mode,typ,scope]|poolsets[i,'N',mode,typ,scope] for t,i in zip(taxa,ix)]
            panel='/'.join([tree,label or 'base',mode,scope,typ,method])
            for model,x in [('raw',raw),('matched',equal),('expected',expected),('size',size),('mean',raw*0)]:
                pred,mn=fit(x,y,b,used,method,regions)
                j=np.isfinite(pred[0]);v=pred[:,j];z=y[j]
                ci=(v[:,z>0]>0).sum(1);cn=(v[:,z<0]<0).sum(1)
                hist=np.unique(np.stack([ci,cn],axis=1),axis=0,return_counts=True)
                agg[panel+'/'+model]=dict(I=int(sum(z>0)),N=int(sum(z<0)),minimum=mn,hist=[[*a,int(b0)] for a,b0 in zip(hist[0].tolist(),hist[1])],avgI=int(sum(v.mean(0)[z>0]>0)),avgN=int(sum(v.mean(0)[z<0]<0)))
                if model=='matched' and method=='purge' and typ=='review' and scope=='gaps':
                    for h,i in enumerate(ix):
                        rows.append([panel,names.get(i,{'PHI':'Mindanao','MOL':'Ambon'}.get(reg[i])),*n[h],*k[h],*c[h],*s[h],*sampled[:,h].mean(0),float((sampled[:,h].sum(1)==0).mean()),y[h],pred[:,h].mean(),(pred[:,h]>0).mean()])
json.dump(agg,open('v26/aggregate.json','w'),separators=(',',':'))
pd.DataFrame(rows,columns='panel island total_I total_N known_I known_N rate_I rate_N S_I S_N matched_I matched_N both_zero D mean_prediction share_predict_I'.split()).to_csv('v26/islands.csv',index=False)
