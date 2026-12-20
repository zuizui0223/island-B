import numpy as np,pandas as pd,pickle,json,itertools
from pathlib import Path
z=pd.read_csv('v29/events.csv')
a,f,trees=pickle.load(open('v29/trees.pkl','rb'))
d,geo,_,src=pickle.load(open('v29/data.pkl','rb'))
m,syn,w=pickle.load(open('v29/m_private.pkl','rb'))
def key(s):return m[s] or s
def genus(s):return s.split()[0]
def dist(x,y):
 u,v=anc[x],anc[y];t=next(k for k in u if k in v)
 return u[t]+v[t]
codes={115.13:'Bali',116.34:'Lombok',121.17:'Flores',123.73:'Cebu',122.44:'Panay',128.13:'Ambon'}
cols=['island','target','profile']
rows=[];out={};records=[]
for tree,anc in trees.items():
 for mode in ['direct','multi']:
    x=z[(z['mode']==mode)&(z.tree==tree)&z.reg.isin(['PHI','LSI','MOL'])].copy()
    for spec in ['regional','tag','no_tomato','no_torvum','no_island_Solanum','no_both_Solanum','no_donor_Solanum','no_shared_genus','complete','one_genus_one_vote','drop_single']:
        q=x.copy()
        if spec=='tag':q.label=q.tag
        if spec in ['no_tomato','no_torvum']:q=q[q.species.ne('Solanum lycopersicum' if spec=='no_tomato' else 'Solanum torvum')]
        if spec in ('no_island_Solanum','no_both_Solanum'):q=q[~q.species.str.startswith('Solanum ')]
        if spec=='complete':q=q[q.mapped==q.total]
        q=q[q.label.isin(['I','N'])]
        q=q[q.groupby(cols).label.transform('nunique')==2]
        cell=[]
        for (i,j,p),h in q.groupby(cols):
            ds=h.donors.iloc[0].split('|')
            if spec in ('no_donor_Solanum','no_both_Solanum'):ds=[s for s in ds if genus(s)!='Solanum']
            if spec=='no_shared_genus':ds=[s for s in ds if genus(s) not in set(map(genus,h.species))]
            if not ds:continue
            assert not set(map(key,h.species))&set(map(key,ds))
            v={}
            for label,b in h.groupby('label'):
                val=[np.mean([dist(s,y) for s in b.species]) for y in ds]
                if spec=='one_genus_one_vote':v[label]=pd.Series(val).groupby(list(map(genus,ds))).mean().mean()
                else:v[label]=np.mean(val)
            diff=v['I']-v['N']
            if spec=='drop_single' and len(ds)==1:continue
            if spec=='regional':
                assert np.isclose(diff,h[h.label=='I'].dist.mean()-h[h.label=='N'].dist.mean(),atol=1e-7)
            cell.append([i,diff])
        res=pd.DataFrame(cell,columns=['island','D']).groupby('island').D.mean()
        for group,sel in [('all',res),('new',res[~res.index.isin(geo.index[geo.tdwg_l3_code=='MOL'])])]:
            values=sel.to_numpy()
            out['/'.join([tree,mode,spec,group])]=[len(values),int(sum(values< -1e-3)),int(sum(values>1e-3)),float(values.sum())]
        for i,v in res.items():
            r=geo.loc[i]
            rows.append([tree,mode,spec,codes.get(round(r.island_longitude,2),r.tdwg_l3_code),v])
        if spec=='regional' and mode=='direct' and tree=='ALLMB':
            for i,b in q.groupby('island'):
                records.append((i,set(map(key,b.species)),set(map(key,'|'.join(b.donors).split('|'))),set(src[src.island_id==i].entity_ID),geo.loc[i].spatial_block))
pd.DataFrame(rows,columns='tree mode model island D'.split()).to_csv('v29/scores.csv',index=False)
def capacity(rec,keys):
 def ok(a,b):return all(a[k]!=b[k] if k==4 else a[k].isdisjoint(b[k]) for k in keys)
 return max(len(sub) for n in range(len(rec)+1) for sub in itertools.combinations(rec,n) if all(ok(a,b) for a,b in itertools.combinations(sub,2)))
caps={}
for name,r in [('all',records),('new',[x for x in records if geo.at[x[0],'tdwg_l3_code']!='MOL'])]:
 caps[name]=[capacity(r,k) for k in [[1],[1,2],[1,2,3,4]]]
print(caps)
json.dump({'scores':out,'capacity':caps},open('v29/aggregate.json','w'))
print(pd.read_csv('v29/scores.csv').query("mode=='direct' and tree=='ALLMB'").pivot(index='model',columns='island',values='D').round(3).to_string())
