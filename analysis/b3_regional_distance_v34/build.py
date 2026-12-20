from pathlib import Path
from collections import defaultdict
import json,pickle
import pandas as pd
import numpy as np
a=pd.read_csv('B3_space_v32.csv',index_col=0)
d,geo,_,src=pickle.load(open('v29/data.pkl','rb'))
_,flora,trees=pickle.load(open('v29/trees.pkl','rb'))
m,_,w=pickle.load(open('v29/m_private.pkl','rb'))
p=pd.read_csv('v32/profiles.csv').query("model=='six' and rare")
rare=[tuple(s.split('/')) for s in p.profile]
axes=list(d.columns)+['petals','corolla','unit']
a=pd.read_csv('B3_space_v32.csv',index_col=0,keep_default_na=False)
hits={s:{'/'.join(t) for t in rare if sum(i!=j for i,j in zip(t,r))==1} for s,r in zip(a.index,a[axes].values)}
cells=pd.read_csv('v32/cells.csv').query("model=='six'")
def species(h,col):return set('|'.join(h[col]).split('|'))-{''}
allfill=species(cells,'I')|species(cells,'N')
sources=src.groupby('island_id').entity_ID.agg(set).to_dict()
def diversity(names,anc):
 edges={}
 for s in names:
    v=list(anc[s].items())
    for (node,l),(_,u) in zip(v,v[1:]):edges[node]=u-l
 return sum(edges.values())
# Reconstruct every qualifying island-only filler, including single-origin cells.
gift=defaultdict(set)
for row in pd.read_csv('v29/lists.csv').itertuples():
 for rec in json.loads(Path(f'v29/cache/{row.list_ID}.json').read_bytes()):
  if str(rec['native'])=='1' and not rec.get('quest_native') and not rec.get('questionable'):gift[row.entity_ID].add(rec['work_species'])
realized={};targets={}
for island,h in flora.groupby('island_id'):
 mainland=set().union(*(gift[k] for k in sources[island]))&hits.keys()
 present=set(h.accepted_species)&hits.keys()
 gaps=set().union(*(hits[s] for s in mainland-present))-set().union(*(hits[s] for s in mainland&present))
 targets[island]=gaps
 realized[island]={s for s in present-mainland if hits[s]&gaps}
from functools import lru_cache
from statistics import mean
from itertools import product
from collections import Counter
@lru_cache(None)
def distance(tree,s,y):
 u,v=trees[tree][s],trees[tree][y]
 k=next(k for k in u if k in v)
 return u[k]+v[k]
presence=flora.groupby('island_id').accepted_species.agg(set).to_dict()
regional=defaultdict(set)
for i,ns in presence.items():regional[geo.at[i,'tdwg_l3_code']].add(i)
def ident(s):return m[s] or s
profiles=defaultdict(set)
for s,ts in hits.items():
 for t in ts:profiles[t].add(s)
out=[];audit=[];refs={}
for tree,anc in trees.items():
 q=cells.query("status=='regional' and tree==@tree")
 for i in presence:
  b=q[q.island==i]
  reg=geo.at[i,'tdwg_l3_code']
  measured=b.D.mean()
  mainland=set.union(*(gift[k] for k in sources[i]))&hits.keys()
  donors=mainland-presence[i]
  refs[i]= {('s',s) for s in species(b,'I')|species(b,'N')|species(b,'donors')}|{('source',k) for k in sources[i]}|{('block',geo.at[i,'spatial_block']),('region',reg)}
  peers=regional[reg]-{i}
  pool=set().union(*(presence[j] for j in peers))&anc.keys()&hits.keys()
  for omit in ['focal','global']:
   excluded={ident(s) for s in realized[i]|(allfill if omit=='global' else set())|mainland}
   allowed=[s for s in sorted(pool) if ident(s) not in excluded]
   origin={o:set() for o in ['N','I']}
   for s in allowed:
    o=w.get((m[s],reg))
    if o in origin:origin[o].add(s)
   for mode in ['all_gaps','observed_targets']:
    vals=[];ds=set()
    for target in sorted(targets[i] if mode=='all_gaps' else set(b.target)):
     nn,ii=(origin[o]&profiles[target] for o in ['N','I'])
     ys=sorted(donors&profiles[target]&anc.keys())
     if not (nn and ii and ys):continue
     delta=mean(distance(tree,s,y) for s in ii for y in ys)-mean(distance(tree,s,y) for s in nn for y in ys)
     pi,pn=diversity(ii,anc),diversity(nn,anc)
     vals.append([delta,(len(ii)-len(nn))/(len(ii)+len(nn)),(pi-pn)/(pi+pn)])
     ds.update(nn|ii);ds.update(ys)
     audit.append([tree,i,omit,mode,target,len(nn),len(ii),pn,pi,len(ys),delta,'|'.join(sorted(nn)),'|'.join(sorted(ii)),'|'.join(ys)])
    if vals:
     out.append([tree,i,reg,omit,mode,len(vals),*np.mean(vals,axis=0),measured,ds])
r=pd.DataFrame(out,columns='tree island region omit mode targets distance richness PD D used'.split())
r.drop(columns='used').to_csv('v34/islands.csv',index=False)
pd.DataFrame(audit,columns='tree island omit mode target N I PD_N PD_I donors distance native_candidates introduced_candidates missing_species'.split()).to_csv('v34/targets.csv',index=False)
res={}
for key,h in r.dropna(subset=['D']).groupby(['tree','omit','mode']):
 h=h[h.D.abs()>.001];groups=[]
 for row in h.itertuples():
  links=refs[row.island]|{('s',s) for s in row.used}
  group=[row]
  for g,k in groups[:]:
   if links&k:groups.remove((g,k));group+=g;links|=k
  groups.append((group,links))
 def score(x,y):return .5 if abs(x)<1e-8 else float(x*y>0)
 result=[]
 for g,k in groups:
  result.append([len(g),sum(v.D>0 for v in g),*[sum(score(getattr(v,col),v.D) for v in g) for col in ['distance','richness','PD']]])
 res['/'.join(key)]=result
Path('v34/counts.json').write_text(json.dumps(res))
from itertools import combinations
subsets={}
for key,h in r.dropna(subset=['D']).groupby(['tree','omit','mode']):
 rows=list(h[h.D.abs()>.001].itertuples())
 links=[refs[v.island]|{('s',s) for s in v.used} for v in rows]
 for n in range(len(rows),0,-1):
  admissible=[g for g in combinations(range(len(rows)),n) if all(links[i].isdisjoint(links[j]) for i,j in combinations(g,2))]
  if admissible:break
 hist=Counter(tuple(sum(score(getattr(rows[i],c),rows[i].D) for i in g) for c in ['distance','richness','PD']) for g in admissible)
 subsets['/'.join(key)]=[n,[[*v,k] for v,k in hist.items()]]
Path('v34/subsets.json').write_text(json.dumps(subsets))
graphs={}
for key,h in r.dropna(subset=['D']).groupby(['tree','omit','mode']):
 rows=list(h[h.D.abs()>.001].sample(frac=1,random_state=340).itertuples())
 links=[refs[v.island]|{('s',s) for s in v.used} for v in rows]
 graphs['/'.join(key)]={'votes':[[score(getattr(v,c),v.D) for c in ['distance','richness','PD']] for v in rows],'conflicts':[[i,j] for i,j in combinations(range(len(rows)),2) if links[i]&links[j]]}
Path('v34/graph.json').write_text(json.dumps(graphs))
