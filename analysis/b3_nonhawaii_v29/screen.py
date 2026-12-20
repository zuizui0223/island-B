import pandas as pd,numpy as np,pickle,json,itertools
from collections import defaultdict
from pathlib import Path
d,geo,_,src=pickle.load(open('v29/data.pkl','rb'))
a,f,trees=pickle.load(open('v29/trees.pkl','rb'))
m,syn,w=pickle.load(open('v29/m_private.pkl','rb'))
def key(s):return m[s] or s
r=d.assign(genus=d.index.str.split().str[0]).groupby(list(d.columns)).genus.nunique()
rare=r.loc[r<=2].reset_index()[d.columns].values
assert len(rare)==37
hit={};profile={}
for s,row in a.iterrows():
    vals=np.array(list(itertools.product(*(v.split('|') for v in row))))
    hit[s]=set(np.flatnonzero(((vals[:,None,:]!=rare).sum(2)==1).all(0)))
    profile[s]='/'.join(row)
g=pd.read_csv('v29/lists.csv')
gift=defaultdict(set);valid=set();native=set()
for row in g.itertuples():
    p=Path(f'v29/cache/{row.list_ID}.json')
    if not p.exists():continue
    data=json.loads(p.read_bytes())
    assert all(int(x['entity_ID'])==row.entity_ID for x in data)
    valid.add(row.list_ID)
    for x in data:
        if str(x['native'])=='1' and not x.get('quest_native') and not x.get('questionable'):
            gift[row.entity_ID].add(x['work_species'])
ok=set(g.entity_ID)-set(g.loc[~g.list_ID.isin(valid),'entity_ID'])
sources=src.groupby('island_id').entity_ID.agg(set).to_dict()
def distance(anc,x,y):
    u,v=anc[x],anc[y]
    t=next(k for k in u if k in v)
    return u[t]+v[t]
out=[];poolrows=[];done=[]
eligible=set(a.index)
for i,h in f.groupby('island_id'):
    if not sources[i]<=ok:continue
    done.append(i)
    b=geo.loc[i];reg=b.tdwg_l3_code
    pool=set().union(*(gift[k] for k in sources[i]))&eligible
    if len(pool&set(d.index))<15:continue
    origin={}
    for row in h.itertuples():
        s=row.accepted_species
        o={'native':'N','introduced':'I'}.get(row.origin_status,'U')
        v=w.get((m[s],reg),'U')
        if row.status_conflict or (o!='U' and v!='U' and o!=v):continue
        origin[s]=(o,v)
    island=set(h.accepted_species)
    for mode,scope in [('direct',set(d.index)),('multi',eligible)]:
        p=pool&scope;q=island&scope
        for j in range(37):
            miss=sorted(s for s in p-q if j in hit[s])
            if not miss or any(j in hit[s] for s in p&q):continue
            by=defaultdict(list)
            for s in sorted(q-p):
                if j in hit[s] and s in origin:by[profile[s]].append(s)
            for prof,xs in by.items():
                if len(xs)<2:continue
                for tree,anc in trees.items():
                    ys=[y for y in miss if y in anc]
                    if not ys:continue
                    for x in xs:
                        if x not in anc:continue
                        ds=[distance(anc,x,y) for y in ys]
                        o,v=origin[x]
                        out.append([i,reg,b.island_latitude,b.island_longitude,b.area_km2,b.spatial_block,mode,tree,j,prof,x,o,v,o if o!='U' else v,np.mean(ds),len(ys),len(miss),'|'.join(ys)])
cols='island reg lat lon area block mode tree target profile species tag wcvp label dist mapped total donors'.split()
z=pd.DataFrame(out,columns=cols)
z.to_csv('v29/events.csv',index=False)
print('lists regions islands',len(valid),len(ok),len(done))
q=z[(z.tree=='ALLMB')&(z.label!='U')]
q=q[q.groupby(['island','mode','target','profile']).label.transform('nunique')==2]
print(q.drop_duplicates(['island','mode','species'])[['reg','lat','lon','mode','species','tag','wcvp','dist']].round(2).to_string(index=False)[:3600])
