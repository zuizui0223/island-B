import pandas as pd,numpy as np,json,pickle,itertools
from pathlib import Path
from statistics import mean
a=pd.read_csv('B3_space_v32.csv',index_col=0,keep_default_na=False)
r=pd.read_csv('v32/cells.csv')
p=pd.read_csv('v32/profiles.csv')
c=pd.read_csv('v32/counts.csv')
_,_,_,src=pickle.load(open('v29/data.pkl','rb'))
sources=src.groupby('island_id').entity_ID.agg(set).to_dict()
out={};scores={};rows=[]
for model,h in p.groupby('model'):
 if model.startswith('stress'):continue
 codes=h.profile.str.split('/',expand=True).apply(lambda s:pd.factorize(s)[0]).values.tolist()
 out[model]=[c.loc[c.model==model,['species','rare','edges','islands','gaps']].values.tolist()[0],[[x,int(y),int(z)] for x,y,z in zip(codes,h.species,h.genera)]]
def names(col):return set('|'.join(col).split('|'))
def components(q):
 groups=[]
 for i,b in q.groupby('island'):
    links={('s',s) for s in names(b.I)|names(b.N)|names(b.donors)}|{('b',b.block.iloc[0])}|{('r',k) for k in sources[i]}
    ids={i}
    for x,y in groups[:]:
        if x&links:
            groups.remove((x,y));links.update(x);ids.update(y)
    groups.append((links,ids))
 return [v for _,v in groups]
for (model,status,tree),base in r.groupby(['model','status','tree']):
 tests={'all':base}
 if model=='six':
    keep=set(a.index[~a.uncertain & a.display.ne('unknown')])
    tests.update(no_tomato=base[~base.I.str.contains('Solanum lycopersicum')],known_fillers=base[[(set((i+'|'+n).split('|'))<=keep) for i,n in zip(base.I,base.N)]],full_mapping=base[base.mapped==base.total],no_congener=base.dropna(subset=['no_congener']).assign(D=lambda b:b.no_congener),no_Solanum=base[~base.I.str.contains('Solanum ')])
 for spec,q in tests.items():
    v=q.groupby('island').D.mean()
    if not len(v):continue
    k='/'.join([model,status,tree,spec])
    cols=q.D/q.groupby('island').D.transform('size')
    assert abs(cols.sum()-v.sum())<1e-6
    gs=components(q)
    x=[v.loc[sorted(t)].sum() for t in gs]
    tail=sum(abs(sum(a*b for a,b in zip(x,sign)))>=abs(v.sum())-1e-8 for sign in itertools.product([-1,1],repeat=len(x)))
    scores[k]=[len(q),len(v),int((v<-.001).sum()),int((v>.001).sum()),round(cols.sum(),7),len(gs),int(tail)]
    if not model.startswith('stress'):
      for i,b in q.groupby('island'):
        rows.append([k,i,b.region.iloc[0],b.lon.iloc[0],len(b),v.at[i]])
pd.DataFrame(rows,columns='panel island region lon n D'.split()).to_csv('v32/islands.csv',index=False)
for f,z in [('space',out),('contrasts',scores)]:Path('v32/'+f+'.json').write_text(json.dumps(z,separators=(',',':'))+'\n')
