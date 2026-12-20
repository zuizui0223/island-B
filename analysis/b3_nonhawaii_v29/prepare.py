from phy import tree,ancestry
import pickle,numpy as np,pandas as pd,zipfile
from pathlib import Path
from collections import defaultdict
d,geo,f,src=pickle.load(open('v29/data.pkl','rb'))
m,syn,w=pickle.load(open('v29/m_private.pkl','rb'))
l=pd.read_csv('v28/dir.gz',low_memory=False)
a=l[l.trait_name.isin(d.columns)&l.quality.isin(['medium','high'])&l.normalized_value.notna()].pivot(index='accepted_species',columns='trait_name',values='normalized_value')[d.columns].dropna()
z=zipfile.ZipFile(next(Path('.').glob('island_chapter1*zip')))
f=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/chapter1_status_flora.csv.gz'))),compression='gzip',low_memory=False)
f=f[f.island_id.isin(geo.index)&f.accepted_species.isin(a.index)]
ancs={}
for name in ['ALLMB','ALLOTB']:
 tips,par=tree(name)
 cand=defaultdict(list)
 for x in tips:
    if x in syn:cand[syn[x]].append(x)
 match={s:tips[s.lower()] for s in a.index if s.lower() in tips}
 for s in a.index:
    if s not in match and m[s] and len(cand[m[s]])==1:match[s]=tips[cand[m[s]][0]]
 ancs[name]={s:ancestry(v,par) for s,v in match.items()}
 print(name,len(match))
pickle.dump((a,f,ancs),open('v29/trees.pkl','wb'))
