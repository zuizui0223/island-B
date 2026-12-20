from panels import panel,cols,pd
from joint import joint,json,itertools
import pickle,numpy as np
ids,A,R,C,flor,focus,donors,gift,env,alt=pickle.load(open('red_private.pkl','rb'))
H=(A-np.eye(len(A)))[:,R].astype(bool)
def make(d,both):
 groups=[]
 for (i,t,p),g in d.groupby(cols):
    taxa=set(g.species)
    if both:
        m=set().union(*(gift.get(j,set()) for j in donors[i]))-flor[i]
        taxa.update(x for x in m if H[ids[x],t])
    groups.append((i,g.block.iloc[0],taxa,g.index))
 # Enumerate all inclusion-maximal sets of compatible cells with Bron-Kerbosch.
 graph={j:{k for k,(_,c,t,_) in enumerate(groups) if k!=j and (c==b or taxa.isdisjoint(t))} for j,(_,b,taxa,_) in enumerate(groups)}
 def maximal(a,p,x):
    if not p and not x:
        yield tuple(sorted(a))
        return
    pivot=max(p|x,key=lambda v:len(p&graph[v]))
    for v in sorted(p-graph[pivot]):
        yield from maximal(a|{v},p&graph[v],x&graph[v])
        p.remove(v)
        x.add(v)
 best=(0,0,0);keep=set()
 for ok in maximal(set(),set(graph),set()):
    score=(len({groups[j][1] for j in ok}),len({groups[j][0] for j in ok}),len(ok))
    if score>best:best=score;keep=set()
    if score==best:keep.add(ok)
 print(best,len(keep))
 for ok in sorted(keep):
    yield d.loc[[v for j in ok for v in groups[j][3]]]
out={}
for name in ['ALLMB','ALLOTB']:
 d=panel(name,'local').query("region!='JAW'").reset_index(drop=True)
 for mode in ['fill','both']:
    for j,z in enumerate(make(d,mode=='both')):
        r=joint(z,cols,'linked')
        assert r['blocks']==r['components']
        out[f'{name}/{mode}/{j+1}']=r
        v,h=r['pivot']
        print(r['positive'],r['delta'],r['n'],sum(n for k,n in h if abs(k)>=abs(v))/r['n'])
json.dump(out,open('v20/independent.json','w'),separators=(',',':'))
