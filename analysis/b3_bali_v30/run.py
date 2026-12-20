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
g=pd.read_csv('v30/lists.csv')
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
src=pd.read_csv('v30/sources.csv')
i,=src.island_id.unique()
assert set(src.entity_ID)==ok and len(valid)==27
sets=src.groupby('source_mode').entity_ID.agg(tuple).to_dict()
base=sets['geo_k5']
for n in range(1,6):
 for ids in itertools.combinations(base,n):sets['sub_'+'_'.join(map(str,ids))]=ids
for label,ids in list(sets.items()):
 if label.startswith('geo'):
    for v in ids:sets[label+'-minus-'+str(v)]=tuple(t for t in ids if t!=v)
assert sets['geo_k20'][:5]==base and sets['geo_k20'][:10]==sets['geo_k10']
for k in range(1,21):sets['prefix'+str(k)]=sets['geo_k20'][:k]
h=f[f.island_id==i];island=set(h.accepted_species)
origin={}
for row in h.itertuples():
 s=row.accepted_species
 o={'native':'N','introduced':'I'}.get(row.origin_status,'U')
 v=w.get((m[s],'LSI'),'U')
 if row.status_conflict or (o!='U' and v!='U' and o!=v):continue
 origin[s]=o if o!='U' else v
P='Plantago major';M='Mallotus paniculatus';T='Solanum torvum'
tests={'all':set(),'no_Solanum':{x for x in island if x.startswith('Solanum ')},'no_Plantago':{P},'no_Mallotus':{M},'no_torvum':{T},'no_both':{P}|{x for x in island if x.startswith('Solanum ')}}
tests['no_Mallotus_no_Solanum']=tests['no_Solanum']|{M}
ledger=pd.read_csv('v28/dir.gz',low_memory=False)
top=ledger[ledger.quality.eq('high')&ledger.trait_name.isin(d.columns)].groupby('accepted_species').trait_name.nunique()
tests['high_fillers_no_Solanum']=tests['no_Solanum']|(island-set(top[top==3].index))
rows=[];cells=[];leave=[];support=[]
for label,ids in sets.items():
 pool=set().union(*(gift[k] for k in ids))&set(a.index)
 for mode,scope in [('direct',set(d.index)),('multi',set(a.index))]:
    p=pool&scope;q=island&scope
    if label.startswith('sub_') and mode=='multi':continue
    pairs=[]
    for j in range(len(rare)):
        miss=sorted(s for s in p-q if j in hit[s])
        shared=sorted(s for s in p&q if j in hit[s])
        if (label.startswith('prefix') or label in ('geo_k5','geo_k10','geo_k20','geo50_climate10')) and j in (8,13):
            support.append([label,mode,j,'/'.join(rare[j]),len(miss),'|'.join(shared),'|'.join(sorted(p&{P,M,T,'Leea angulata','Psidium guajava'}))])
        if not miss or shared:continue
        by=defaultdict(list)
        for s in sorted(q-p):
            if j in hit[s] and origin.get(s) in ('I','N'):by[profile[s]].append(s)
        pairs.extend((j,prof,b,miss) for prof,b in by.items() if len(set(origin[x] for x in b))==2)
    for tree,anc in trees.items():
        def estimate(remove,skip=None,full=False,unique=False):
            vals=[]
            for j,prof,b,miss in pairs:
                ys=[y for y in miss if y in anc and y!=skip]
                if not ys or (full and len(ys)!=len(miss)):continue
                x=[[s for s in b if origin[s]==role and s in anc and s not in remove] for role in ('I','N')]
                if not all(x):continue
                assert not set(map(key,x[0]+x[1]))&set(map(key,ys))
                diffs=[np.mean([distance(anc,s,y) for s in x[0]])-np.mean([distance(anc,s,y) for s in x[1]]) for y in ys]
                vals.append([j,prof,'|'.join(x[0]),'|'.join(x[1]),len(ys),len(miss),np.mean(diffs),dict(zip(ys,diffs))])
            if not vals:return vals,None
            if unique:
                grouped=defaultdict(list)
                for v in vals:grouped[v[1]].extend(v[-1].items())
                return vals,np.mean([np.mean(list(dict(z).values())) for z in grouped.values()])
            return vals,float(np.mean([v[-2] for v in vals]))
        for model in [*tests,'full_no_Solanum','unique_no_Solanum']:
            rm=tests[model] if model in tests else tests['no_Solanum']
            vals,D=estimate(rm,full=model=='full_no_Solanum',unique=model=='unique_no_Solanum')
            rows.append([tree,mode,label,len(ids),model,len(vals),D])
            if label in ('geo_k5','geo_k10','geo_k20','geo50_climate10') and model in ('all','no_Solanum'):
                for v in vals:cells.append([tree,mode,label,model,*v[:-1]])
                for y in sorted(set(y for v in vals for y in v[-1])):
                    tmp,z=estimate(rm,y)
                    leave.append([tree,mode,label,model,y,len(tmp),z])
r=pd.DataFrame(rows,columns='tree mode source k model cells D'.split())
r.to_csv('v30/results.csv',index=False)
pd.DataFrame(cells,columns='tree mode source model target profile I N mapped total D'.split()).to_csv('v30/cells.csv',index=False)
pd.DataFrame(leave,columns='tree mode source model omitted cells D'.split()).to_csv('v30/leave.csv',index=False)
pd.DataFrame(support,columns='source mode target rare missing shared shared_fillers'.split()).to_csv('v30/support.csv',index=False)
print(r.query('tree=="ALLMB" and mode=="direct" and source in ["geo_k5","geo_k10","geo_k20","geo50_climate10"]').pivot(index='source',columns='model',values='D').round(3).to_string())
