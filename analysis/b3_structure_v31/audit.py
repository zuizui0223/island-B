import pandas as pd, pickle
from statistics import mean
q=pd.read_csv('v31/pairs.csv')
trees=pickle.load(open('v29/trees.pkl','rb'))[2]
out=[]
for tree,anc in trees.items():
 for reg,lon,I,N in [('PHI',123.73,'Solanum torvum','Cynanchum ovalifolium'),('LSI',115.13,'Solanum torvum','Leea angulata')]:
    x=q[(q.tree==tree)&(q.lon.round(2)==lon)&(q.target==13)].set_index('species')
    def dist(a,b):
        u,v=anc[a],anc[b]
        t=next(k for k in u if k in v)
        return u[t]+v[t]
    dif={s:dist(I,s)-dist(N,s) for s in x.at[I,'donors'].split('|')}
    assert abs(mean(dif.values())-(x.at[I,'dist']-x.at[N,'dist']))<1e-6
    vals=[mean(v for s,v in dif.items() if s!=t) for t in dif]
    clean=[v for s,v in dif.items() if s.split()[0] not in (I.split()[0],N.split()[0])]
    out.append([tree,reg,len(dif),mean(dif.values()),min(vals),max(vals),len(clean),mean(clean)])
r=pd.DataFrame(out,columns='tree reg n D min_leave max_leave n_other D_other'.split())
print(r)
r.to_csv('v31/donor.csv',index=False)
c=pd.read_csv('v30/cells.csv').query("mode=='direct' and model=='all'")
for t in trees:
 z=c[c.tree==t]
 assert set(z.source)=={'geo_k5','geo_k10'}
 assert set(z[z.source=='geo_k10'].I)=={'Plantago major'}
 assert set(z[z.source=='geo_k10'].N)=={'Mallotus paniculatus'}
