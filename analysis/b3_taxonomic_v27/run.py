import pandas as pd,numpy as np,json
rng=np.random.default_rng(122027)
B=10000
a=pd.read_csv('v27/private.csv')
out={}
def permutation(a,groups,stat):
 g=pd.factorize(pd.MultiIndex.from_frame(a[groups]))[0]
 order=np.argsort(g)
 x=a.covered.values.astype(int)
 obs=stat(x);res=[]
 for _ in range(B):
    ix=np.lexsort((rng.random(len(g)),g))
    draw=np.empty_like(x);draw[order]=x[ix]
    res.append(stat(draw))
 return [int(obs),float(np.mean(res)),int(sum(z>=obs for z in res)),B]
for level in ['family','genus']:
 t=pd.factorize(a[level])[0]
 def pairs(x):
    k=np.bincount(t,weights=x)
    return int(k@(k-1)/2)
 out[level]={'pair_test':permutation(a,['pattern','frequency']+(['family'] if level=='genus' else []),pairs)}
 b=a[a.pattern!='introduced,native'].copy()
 b['I']=b.pattern.eq('introduced')
 groups=[level,'frequency']
 g=b.groupby(groups).I.transform('mean')
 b=b[(g>0)&(g<1)]
 def contrast(x):return x[b.I.values].sum()
 tab=b.groupby('I').covered.agg(['size','sum'])
 out[level].update(contrast=permutation(b,groups,contrast),support=tab.values.tolist(),strata=b.groupby(groups).ngroups)
 b=a[a.pattern!='introduced,native'].copy()
 b['I']=b.pattern.eq('introduced')
 groups=[level,'where']
 g=b.groupby(groups).I.transform('mean')
 b=b[(g>0)&(g<1)]
 out[level].update(exact=permutation(b,groups,contrast),exact_support=b.groupby('I').covered.agg(['size','sum']).values.tolist(),exact_strata=b.groupby(groups).ngroups)
print(out)
d=pd.read_csv('v26/islands.csv')
d=d[d.panel.str.contains('/base/tag/|/MA/range/|/base/range/')]
rng=np.random.default_rng(122028)
records=[];scores={}
for panel,x in d.groupby('panel'):
 y=x.D.to_numpy()>0
 n=x[['total_I','total_N']].values;k=x[['known_I','known_N']].values;s=x[['S_I','S_N']].values
 assert (k>0).all() and (s<=k).all()
 # No training. Unknown eligibility odds relative to same-island known species.
 p=rng.beta(s+.5,k-s+.5,size=(B,len(x),2))
 def score(name,delta):
    ci=(delta[:,y]>0).sum(1);cn=(delta[:,~y]<0).sum(1)
    h,c=np.unique(np.column_stack((ci,cn)),axis=0,return_counts=True)
    scores[panel+'/'+name]=[int(y.sum()),int((~y).sum()),[list(map(int,[i,j,count])) for (i,j),count in zip(h,c)]]
 score('raw',(s[:,0]-s[:,1])[None,:])
 point=n*s/k
 score('equal_rate',(point[:,0]-point[:,1])[None,:])
 v={}
 for prior in ['Jeffreys','uniform']:
    if prior=='uniform':p=rng.beta(s+1,k-s+1,size=(B,len(x),2))
    for role in range(2):
        for scale in [.25,.5,1,2,4]:
            q=p[:,:,role]*scale/(1-p[:,:,role]+p[:,:,role]*scale)
            v[role,scale]=s[:,role]+rng.binomial(n[:,role]-k[:,role],q)
    for ri in [.25,.5,1,2,4]:
        for rn in [.25,.5,1,2,4]:
            delta=v[0,ri]-v[1,rn]
            score(f'{prior}_{ri}_{rn}',delta)
    if prior=='Jeffreys':
        delta=v[0,1]-v[1,1]
        for j,(_,r) in enumerate(x.iterrows()):
            low=v[0,.5][:,j]-v[1,2][:,j];high=v[0,2][:,j]-v[1,.5][:,j]
            records.append([panel,r.island,r.D,r.S_I,r.S_N,*point[j],(delta[:,j]>0).mean(),(delta[:,j]==0).mean(),(low>0).mean(),(high>0).mean(),r.S_I>r.S_N+r.total_N-r.known_N or r.S_N>r.S_I+r.total_I-r.known_I])
pd.DataFrame(records,columns='panel island D S_I S_N scaled_I scaled_N pI tie pI_half_double pI_double_half identified_without_assumptions'.split()).to_csv('v27/diagnostics.csv',index=False)
json.dump(dict(taxonomy=out,scores=scores),open('v27/aggregate.json','w'),separators=(',',':'))
