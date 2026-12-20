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
rows=[];folds={}
for (tree,status),q in cells.groupby(['tree','status']):
 anc=trees[tree]
 for exclusion in ['local','global','all_realized','same_gaps']:
  records=[];links={}
  for island,h in flora.groupby('island_id'):
   b=q[q.island==island];y=b.D.mean() if len(b) else None
   excluded=allfill if exclusion=='global' else species(cells[cells.island==island],'I')|species(cells[cells.island==island],'N')
   if exclusion in ('all_realized','same_gaps'):excluded=realized[island]
   reg=geo.at[island,'tdwg_l3_code']
   pools={'I':set(),'N':set()}
   for r in h.itertuples():
    s=r.accepted_species
    if exclusion=='same_gaps' and not (hits.get(s,set())&targets[island]):continue
    if not hits.get(s) or s in excluded or r.status_conflict:continue
    tag={'native':'N','introduced':'I'}.get(r.origin_status,'U')
    area=w.get((m[s],reg),'U')
    if tag!='U' and area not in ('U',tag):continue
    o=area if status=='regional' and tag=='U' else tag
    if o in pools:pools[o].add(s)
   vals=[]
   for o in ['I','N']:
    ns=pools[o];mapped=ns&anc.keys()
    vals.extend([len(ns),len(mapped),diversity(mapped,anc)])
   rows.append([tree,status,exclusion,island,*vals,y])
   if y is None or abs(y)<=.001:continue
   def rel(i,j):return (i-j)/(i+j) if i+j else 0.
   records.append((island,[rel(vals[0],vals[3]),rel(vals[2],vals[5]),int(y>0)]))
   links[island]={('species',s) for s in species(b,'I')|species(b,'N')|species(b,'donors')}|{('source',k) for k in sources[island]}|{('block',geo.at[island,'spatial_block'])}
  groups=[]
  for i,_ in records:
   joined={i};keys=links[i].copy()
   for part,v in groups[:]:
    if keys&v:groups.remove((part,v));joined.update(part);keys.update(v)
   groups.append((joined,keys))
  folds['/'.join([tree,status,exclusion])]=[[v for i,v in records if i in part] for part,_ in groups]
pd.DataFrame(rows,columns='tree status exclusion island S_I mapped_I PD_I S_N mapped_N PD_N D'.split()).to_csv('v33/pools.csv',index=False)
Path('v33/folds.json').write_text(json.dumps(folds))
