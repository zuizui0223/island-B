import pickle,numpy as np,pandas as pd
from phy import tree,ancestry
from collections import defaultdict
ids,A,R,C,flor,focus,donors,gift,env,alt=pickle.load(open('red_private.pkl','rb'))
H=(A-np.eye(len(A)))[:,R].astype(bool)
m,syn,w=pickle.load(open('v19/m_private.pkl','rb'))
g=pd.read_csv('matches_private.csv')
g['ext']=[w.get((m[s],r),'U') for s,r in zip(g.species,g.region)]
g['accepted']=g.species.map(m)
def hits(s):return H[[ids[x] for x in s]]
events=[]
for i in focus:
 if env.at[i,'analysis_regime']!='tropical':continue
 s=set().union(*(gift.get(j,set()) for j in donors[i]))
 b=flor[i]&s;o=sorted(flor[i]-s);a=sorted(s-b)
 h=hits(o);l=hits(a)
 for j in np.where(~hits(b).any(0)&h.any(0)&l.any(0))[0]:
    events.append((i,j,np.array(o)[h[:,j]],np.array(a)[l[:,j]]))
fill=set(x for i,j,o,a in events for x in o)
main=set(x for i,j,o,a in events for x in a)
print(len(events),len(fill),len(main))
for name in ['ALLMB','ALLOTB']:
 tips,par=tree(name)
 cand=defaultdict(list)
 for x in tips:
    if x in syn:cand[syn[x]].append(x)
 match={s:[s.lower()] if s.lower() in tips else cand[m[s]] for s in ids}
 anc={s:ancestry(tips[s],par) for group in match.values() for s in group}
 def path(x,y):
    a,b=anc[x],anc[y]
    k=next(t for t in a if t in b)
    return a[k]+b[k]
 rows=[]
 for i,j,o,a in events:
    z=[x for x in a if match[x]]
    if not z:continue
    for x in o:
        if match[x]:
            ds=[np.mean([path(t,u) for t in match[x] for u in match[y]]) for y in z]
            rows.append([i,x,j,ids[x],np.mean(ds),x.lower() in tips,len(z)==len(a),len(z),len(a)])
 d=pd.DataFrame(rows,columns='island species target profile dist direct_tip full n total'.split()).merge(g,on=['island','species'],validate='m:1')
 d.to_csv('v19/'+name+'multi_private.csv',index=False)
