import pandas as pd,numpy as np,itertools,json
d=pd.read_csv('v26/islands.csv');e=pd.read_csv('v28/traits.csv')
names={'J':'Jamaica','O':"O'ahu",'M':"Moloka'i"}
H={"O'ahu","Moloka'i","Läna'i","Kaua'i","Hawai'i (Big Island)",'Maui'}
groups=[H,{'Jamaica'},{'Reunion','Mauritius island'},{'Niue','Tahiti, French Polynesia (Society Islands)'}]
out={}
for panel,p in d.groupby('panel'):
 if '/base/tag/' not in panel:continue
 p=p.set_index('island')
 y=p.D.values
 folds=[p.index.isin(h) for h in groups]
 grid=np.array(list(itertools.product(*([(u,v) for u in range(1+sum(e.island==c)) for v in range(u+1)] for c in names))))
 target=p.index.isin(names.values())
 for model in ['raw','scaled']:
    s=np.tile(p.S_N.values,(len(grid),1));k=np.tile(p.known_N.values,(len(grid),1))
    for col,(c,i) in enumerate(names.items()):
        idx=p.index.get_loc(i)
        s[:,idx]+=grid[:,col,1];k[:,idx]+=grid[:,col,0]
    i=p.S_I.values
    if model=='scaled':
        i=i*p.total_I.values/p.known_I.values;s=s*p.total_N.values/k
    x=(i-s)/(i+s)
    pred=np.zeros_like(x)
    for z in folds:
        w=sum((u/u.sum() for u in folds if not (u&z).any()))/3
        mu=(x*w).sum(1,keepdims=True)
        diff=x-mu;den=(diff**2*w).sum(1,keepdims=True)
        slope=np.divide((diff*w*y).sum(1,keepdims=True),den,out=np.zeros_like(mu),where=den>1e-12)
        pred[:,z]=w@y+slope*diff[:,z]
    for m,v in [('fixed',x),('blocked',pred)]:
        a=(v*y>0)
        out[panel.split('/')[0]+'/'+model+'/'+m]=[len(grid),np.bincount(a.sum(1),minlength=12).tolist(),np.bincount(a[:,target].sum(1),minlength=4).tolist()]
json.dump(out,open('v28/partial.json','w'))
print(out)
