import pandas as pd,numpy as np,json
e=pd.read_csv('v29/recovered.csv')
d=pd.read_csv('v26/islands.csv')
names={'J':'Jamaica','O':"O'ahu",'M':"Moloka\'i"}
haw={'O\'ahu','Moloka\'i',"Läna'i","Kaua'i","Hawai'i (Big Island)",'Maui'}
B=10000;out={};detail=[]
def relative(v):
 den=v.sum(axis=-1)
 return np.divide(v[...,0]-v[...,1],den,out=np.zeros_like(den,dtype=float),where=den>0)
def classify(x,y,idx):
 u=x[:,idx];v=y[idx]
 a=u.mean(1,keepdims=True);z=u-a
 den=(z*z).sum(1,keepdims=True)
 return v.mean()+np.divide((z*(v-v.mean())).sum(1,keepdims=True),den,out=np.zeros_like(a),where=den>1e-12)*(x-a)
for panel,p in d.groupby('panel'):
 if '/base/tag/' not in panel and '/MA/range/' not in panel:continue
 tree,lab=panel.split('/')[:2]
 p=p.set_index('island')
 mask=p.index.isin(names.values())
 train=~p.index.isin(haw|set(names.values()))
 y=p.D.values
 assert not any(mask&train)
 for scenario in ['old','near','broad','no_head','no_Cyrtandra','any','none','all']:
    rng=np.random.default_rng(28261220)
    k=p[['known_I','known_N']].values.copy();s=p[['S_I','S_N']].values.copy();n=p[['total_I','total_N']].values.copy()
    for c,island in names.items():
        j=p.index.get_loc(island)
        a=e[e.island==c]
        if scenario=='old':continue
        if scenario=='no_head':a=a[a.form!='composite_head']
        if scenario=='no_Cyrtandra':a=a[~a.species.str.startswith('Cyrtandra ')]
        k[j,1]+=len(a)
        s[j,1]+=int(a[scenario if scenario in ('near','broad','any') else 'near'].sum()) if scenario not in ('all','none') else (len(a) if scenario=='all' else 0)
    assert (k>=s).all() and (n>=k).all()
    r=relative(s)[None,:]
    adj=relative(n*s/k)[None,:]
    t=np.minimum(k,np.floor(n*(k/n).min(1,keepdims=True)+rng.random((B,len(k),2))).astype(int))
    v=rng.hypergeometric(s,k-s,t)
    x=relative(v)
    for model,pred in [('raw',r),('scaled',adj),('thin',x),('fit_scaled',classify(adj,y,train)),('fit_thin',classify(x,y,train))]:
        for scope,ix in [('three',mask),('full',np.ones(len(y),bool))]:
            if scope=='full' and model.startswith('fit'):continue
            i=ix&(y>0);u=ix&(y<0)
            ci=(pred[:,i]>0).sum(1);cn=(pred[:,u]<0).sum(1)
            hist,freq=np.unique(np.column_stack((ci,cn)),axis=0,return_counts=True)
            out['/'.join([tree,lab,scenario,model,scope])]=[int(i.sum()),int(u.sum()),[[int(a),int(b),int(c)] for (a,b),c in zip(hist,freq)]]
        for j in np.where(mask)[0]:
            detail.append([tree,lab,scenario,model,p.index[j],*k[j],*s[j],r[0,j],adj[0,j],y[j],pred[:,j].mean(),(pred[:,j]>0).mean(),(pred[:,j]<0).mean(),(pred[:,j]*y[j]>0).mean()])
pd.DataFrame(detail,columns='tree panel scenario model island known_I known_N S_I S_N relative scaled D prediction share_I share_N correct'.split()).to_csv('v29/predictions.csv',index=False)
json.dump(out,open('v29/poolbase.json','w'),separators=(',',':'))
