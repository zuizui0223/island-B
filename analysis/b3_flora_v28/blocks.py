from test import *
res={};predictions=[]
for panel,p in d.groupby('panel'):
 if '/base/tag/' not in panel and '/MA/range/' not in panel:continue
 tree,lab=panel.split('/')[:2]
 p=p.set_index('island')
 y=p.D.values;mask=p.index.isin(names.values())
 for scenario in ['old','near','broad','no_Cyrtandra']:
    k=p[['known_I','known_N']].values.copy();s=p[['S_I','S_N']].values.copy();n=p[['total_I','total_N']].values.copy()
    for c,island in names.items():
        j=p.index.get_loc(island);a=e[e.island==c]
        if scenario=='old':continue
        if scenario=='no_Cyrtandra':a=a[~a.species.str.startswith('Cyrtandra ')]
        k[j,1]+=len(a);s[j,1]+=a['broad' if scenario=='broad' else 'near'].sum()
    rng=np.random.default_rng(28261220)
    t=np.minimum(k,np.floor(n*(k/n).min(1,keepdims=True)+rng.random((B,len(k),2))).astype(int))
    v=rng.hypergeometric(s,k-s,t)
    for group in ['islands','ocean']:
        folds=[]
        pac=haw|{'Niue','Tahiti, French Polynesia (Society Islands)'}
        indian={'Reunion','Mauritius island'}
        for h in ([haw,indian,{'Niue','Tahiti, French Polynesia (Society Islands)'},{'Jamaica'},{'Ambon','Mindanao'}] if group=='islands' else [pac,indian,{'Jamaica'},{'Ambon','Mindanao'}]):
            z=p.index.isin(h)
            if z.any():folds.append(z)
        assert np.all(np.sum(folds,axis=0)==1)
        for model,x in [('scaled',relative(n*s/k)[None,:]),('thin',relative(v))]:
            pred=np.zeros_like(x);fallback=0
            for z in folds:
                w=np.zeros(len(p))
                for u in folds:
                    if (u&z).any():continue
                    w[u]=1/u.sum()
                assert w[z].sum()==0
                w/=w.sum();a=(x*w).sum(1,keepdims=True)
                diff=x-a;den=(diff**2*w).sum(1,keepdims=True)
                fallback+=int(np.sum(den<=1e-12))
                beta=np.divide((diff*w*y).sum(1,keepdims=True),den,out=np.zeros_like(a),where=den>1e-12)
                pred[:,z]=(w@y)+beta*diff[:,z]
            for j in np.where(mask)[0]:predictions.append([tree,lab,scenario,group,model,p.index[j],y[j],pred[:,j].mean(),(pred[:,j]*y[j]>0).mean()])
            for scope,ix in [('three',mask),('full',np.ones(len(y),bool))]:
                i=ix&(y>0);u=ix&(y<0)
                ci=(pred[:,i]>0).sum(1);cn=(pred[:,u]<0).sum(1)
                hist,freq=np.unique(np.column_stack((ci,cn)),axis=0,return_counts=True)
                res['/'.join([tree,lab,scenario,group,model,scope])]=[int(i.sum()),int(u.sum()),[[int(a),int(b),int(c)] for (a,b),c in zip(hist,freq)]]
pd.DataFrame(predictions,columns='tree panel scenario group model island D prediction correct'.split()).to_csv('v28/blocks.csv',index=False)
json.dump(res,open('v28/block.json','w'),separators=(',',':'))
