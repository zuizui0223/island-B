"""From workspace root, PYTHONPATH=v19 python v21/prepare.py."""
import json,pickle,numpy as np,pandas as pd
from phy import tree,ancestry
from collections import defaultdict
ids,A,R,C,flor,focus,donors,gift,env,alt=pickle.load(open('red_private.pkl','rb'))
H=(A-np.eye(len(A)))[:,R].astype(bool)
m,syn,w=pickle.load(open('v19/m_private.pkl','rb'))
out={}
for t in ['ALLMB','ALLOTB','WP']:
 raw=pd.read_csv('v19/'+t+'_private.csv')
 tips,par=tree(t)
 cand=defaultdict(list)
 for x in tips:
    if x in syn:cand[syn[x]].append(x)
 match={s:tips[s.lower()] for s in ids if s.lower() in tips}
 for s in ids:
    if s not in match and m[s] and len(cand[m[s]])==1:match[s]=tips[cand[m[s]][0]]
 def distance(x,y):
    a,b=[ancestry(match[k],par) for k in (x,y)]
    k=next(k for k in a if k in b)
    return a[k]+b[k]
 for name,lat,lon,n,x in [('Ambon',-3.654,128.127,'Myristica fragrans','Jatropha curcas'),('Mindanao',7.856,124.816,'Litsea garciae','Calliandra surinamensis')]:
    i,=env[(abs(env.island_latitude-lat)<.03)&(abs(env.island_longitude-lon)<.03)].index
    a=raw[(raw.island==i)&raw.species.isin([n,x])].set_index('species')
    assert len(a)==2 and a.profile.nunique()==a.target.nunique()==1 and a.direct_tip.all()
    j=int(a.target.iloc[0])
    s=set().union(*(gift.get(k,set()) for k in donors[i]))
    assert not any(H[ids[z],j] for z in s&flor[i])
    y=sorted(z for z in s-flor[i] if H[ids[z],j] and z in match)
    D=np.array([[distance(k,z) for z in y] for k in [n,x]])
    assert len(y)==a.n.iloc[0] and np.allclose(D.mean(1),a.loc[[n,x],'dist'],rtol=0,atol=1e-7)
    diff=D[0]-D[1]
    print(t,name,dict(zip(y,diff.round(3).tolist())))
    loo=(sum(diff)-diff)/(len(y)-1)
    out[t+'/'+name]=dict(n=len(y),total=int(a.total.iloc[0]),native=D[0].mean(),introduced=D[1].mean(),nearest_gap=D[0].min()-D[1].min(),loo=[min(loo),max(loo)],positive=int(sum(diff>1e-3)),ties=int(sum(abs(diff)<=1e-3)),drop_legume=float(diff[[z!='Senegalia pennata' for z in y]].mean()) if name=='Mindanao' else None)
json.dump(out,open('v21/summary.json','w'),indent=2)
