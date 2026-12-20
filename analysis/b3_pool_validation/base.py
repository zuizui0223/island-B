import pickle,numpy as np,pandas as pd,itertools
from sample import sample
ids,A,R,C,flor,focus,donors,gift,env,alt=pickle.load(open('red_private.pkl','rb'))
H=(A-np.eye(len(A)))[:,R].astype(bool)
extra,complete,boost,rare,main,partial=pickle.load(open('v24/trait_private.pkl','rb'))
m,syn,w=pickle.load(open('v24/m_private.pkl','rb'))
f=pd.read_csv('v22/flora_private.csv')
g=pd.read_csv('matches_private.csv')
alien=set(zip(g[g.strict].island,g[g.strict].species))
focal=sample('ALLMB','MA')
def key(s):return m.get(s) or s
ex=set(map(key,set(focal.species)|set(sample('ALLOTB','MA').species)))
reg=focal.groupby('island').region.first().to_dict()
def hits(s):return H[[ids[x] for x in s]]
def inputs(i,mode):
 h=f[f.island_id.eq(i)]
 S=set().union(*(gift.get(j,set()) for j in donors[i]))
 gaps=np.flatnonzero(hits(S-flor[i]).any(0)&~hits(S&flor[i]).any(0))
 block=set(map(key,set().union(*(main[j] for j in donors[i]))))|ex
 block.update(key(s) for s in h[h.status_conflict|h.origin_status.eq('introduced')|h.alien].accepted_species)
 block.update(key(s) for j,s in alien if j==i)
 sp=set(h[h.origin_status.eq('native') if mode=='tag' else h.in_range].accepted_species)|extra[i]
 return sorted(s for s in sp if key(s) not in block and w.get((m.get(s),reg[i]))!='I'),gaps
