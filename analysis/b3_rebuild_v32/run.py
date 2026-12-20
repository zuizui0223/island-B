import pandas as pd,numpy as np,pickle,json
from collections import defaultdict
from pathlib import Path
from functools import lru_cache
from statistics import mean
d,geo,_,src=pickle.load(open('v29/data.pkl','rb'))
_,f,trees=pickle.load(open('v29/trees.pkl','rb'))
m,_,w=pickle.load(open('v29/m_private.pkl','rb'))
a=pd.read_csv('B3_space_v32.csv',index_col=0,keep_default_na=False)
assert set(a.index)==set(d.index)
g=pd.read_csv('v29/lists.csv')
gift=defaultdict(set)
for row in g.itertuples():
 data=json.loads(Path(f'v29/cache/{row.list_ID}.json').read_bytes())
 for x in data:
    assert int(x['entity_ID'])==row.entity_ID
    if str(x['native'])=='1' and not x.get('quest_native') and not x.get('questionable'):gift[row.entity_ID].add(x['work_species'])
sources=src.groupby('island_id').entity_ID.agg(set).to_dict()
pools={}
for i,h in f.groupby('island_id'):
 reg=geo.at[i,'tdwg_l3_code']
 origin={}
 for row in h.itertuples():
    s=row.accepted_species
    o={'native':'N','introduced':'I'}.get(row.origin_status,'U')
    v=w.get((m[s],reg),'U')
    if row.status_conflict or (o!='U' and v!='U' and o!=v):continue
    origin[s]=(o,o if o!='U' else v)
 pools[i]=(set().union(*(gift[k] for k in sources[i]))&set(d.index),set(h.accepted_species)&set(d.index),origin)
assert len(pools)==117
@lru_cache(None)
def dist(t,x,y):
 u,v=trees[t][x],trees[t][y];k=next(k for k in u if k in v)
 return u[k]+v[k]
C,F,S=d.columns
A=[C,F,S,'petals','corolla','unit']
strict=(~a.uncertain)&a.display.ne('unknown')
specs={'legacy':(a,[C,F,S]),'six':(a,A),'short':(a,A[:-2]+['short_class','unit']),'detail':(a,A[:-1]+['display']),'five':(a,[C,S,'petals','corolla','unit']),'resolved':(a[strict],A),'resolved_detail':(a[strict],A[:-1]+['display']),'certain':(a[~a.uncertain],A),'one_genus':(a,A),'three_genera':(a,A),'leea_fused':(a.copy(),A),'joint':(a,A)}
specs['leea_fused'][0].at['Leea angulata','corolla']='fused'
rng=np.random.default_rng(320117)
for rep in range(64):
 z=a.copy()
 # Joint genus-level stress flips for uncertain petal fusion. No estimated probabilities.
 gs=sorted(set(z.loc[z.uncertain & z.petals.eq('present'),'genus']))
 flip=z.uncertain & z.petals.eq('present') & z.genus.isin(rng.choice(gs,len(gs)//2,replace=False))
 z.loc[flip,'corolla']=z.loc[flip,'corolla'].map({'free':'fused','fused':'free'})
 for fam,h in z.groupby('family'):
    missing=h.index[h.display.eq('unknown')]
    if len(missing):
        known=h.loc[h.display.ne('unknown'),'unit']
        if len(known)<5:known=a.loc[a.display.ne('unknown'),'unit']
        z.loc[missing,'unit']=rng.choice(known.to_numpy(),size=len(missing))
 specs['stress%02d'%rep]=(z,A)
rows=[];stats=[];combos=[]
for name,(data,cols) in specs.items():
 mat=data[cols].copy()
 if 'display' in cols:mat.loc[mat.display=='unknown','display']='axis'
 if name=='joint':
    mat['perianth']=mat.pop('petals')+'_'+mat.pop('corolla')
 groups=defaultdict(set)
 for s,r in zip(mat.index,mat.values):groups[tuple(r)].add(s)
 threshold={'one_genus':1,'three_genera':3}.get(name,2)
 rare=[]
 for k,b in groups.items():
    n=len({y.split()[0] for y in b})
    if n<=threshold:rare.append(k)
    combos.append([name,'/'.join(k),len(b),n,n<=threshold])
 hits=defaultdict(set);profiles={};edges=0
 for k,b in groups.items():
    near={j for j in rare if sum(u!=v for u,v in zip(j,k))==1}
    edges+=len(near)
    for s in b:hits[s]=near;profiles[s]=k
 valid=gaps=0
 for i,(p0,q0,origin) in pools.items():
    p=p0&profiles.keys();q=q0&profiles.keys()
    if len(p)<15:continue
    valid+=1
    shared=set().union(*(hits[s] for s in p&q))
    miss=defaultdict(list);by=defaultdict(list)
    for s in sorted(p-q):
        for j in hits[s]-shared:miss[j].append(s)
    gaps+=len(miss)
    for s in sorted((q-p)&origin.keys()):
        for j in hits[s]&miss.keys():by[j,profiles[s]].append(s)
    for (j,k),b in sorted(by.items()):
        for id,status in enumerate(['explicit','regional']):
            if name.startswith('stress') and id==0:continue
            if not {'I','N'}<={origin[s][id] for s in b}:continue
            for t,anc in trees.items():
                ys=[y for y in miss[j] if y in anc]
                if not ys:continue
                ii,nn=([s for s in b if origin[s][id]==l and s in anc] for l in ['I','N'])
                if not ii or not nn:continue
                assert not {m[y] or y for y in ys}&{m[s] or s for s in ii+nn}
                def score(ds):return mean(mean(dist(t,s,y) for s in ii)-mean(dist(t,s,y) for s in nn) for y in ds) if ds else None
                clean=[y for y in ys if y.split()[0] not in {s.split()[0] for s in ii+nn}]
                rows.append([name,status,t,i,geo.at[i,'tdwg_l3_code'],round(geo.at[i,'island_longitude'],3),geo.at[i,'spatial_block'],'/'.join(j),'/'.join(k),'|'.join(ii),'|'.join(nn),'|'.join(ys),len(ys),len(miss[j]),score(ys),score(clean)])
 stats.append([name,len(data),len(groups),len(rare),edges,valid,gaps])
 print(stats[-1],flush=True)
pd.DataFrame(stats,columns='model species profiles rare edges islands gaps'.split()).to_csv('v32/counts.csv',index=False)
pd.DataFrame(combos,columns='model profile species genera rare'.split()).to_csv('v32/profiles.csv',index=False)
pd.DataFrame(rows,columns='model status tree island region lon block target profile I N donors mapped total D no_congener'.split()).to_csv('v32/cells.csv',index=False)
