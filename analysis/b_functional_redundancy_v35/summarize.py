"""Privacy-preserving moments, equal source-component weights. Exploratory."""
import pandas as pd,numpy as np,json
from pathlib import Path
from scipy.stats import t
root=Path('v35')
p=pd.read_csv(root/'pairs.csv');f=pd.read_csv(root/'focal.csv')
web=['study','year','net','lat','lon']
def moments(x):
 x=np.asarray(x,float);return dict(n=len(x),sum=float(x.sum()),ss=float(x@x),positive=int((x>0).sum()),negative=int((x<0).sum()))
def fit(g,y,phy):
 g=g.copy();g['degree_sum']=np.log(g.k+g.l);g['degree_ratio']=np.abs(np.log(g.k/g.l))
 xx=['distance','degree_sum','degree_ratio']+(['phylo'] if phy else [])
 cols=xx+[y]
 # within-network centering, equal web weight
 b=g.groupby(web,dropna=False)
 z=g[cols]-b[cols].transform('mean')
 w=1/np.sqrt(b.distance.transform('size').to_numpy())
 X=z[xx].to_numpy()*w[:,None];Y=z[y].to_numpy()*w
 if len(g)<10 or np.linalg.matrix_rank(X)<len(xx):return None
 return float(np.linalg.lstsq(X,Y,rcond=None)[0][0])
def bycomp(d,y,phy):
 vals=[fit(g,y,phy) for _,g in d.groupby('component')]
 return [v for v in vals if v is not None]
out={'pair':[], 'rare':[],'contrasts':[]}
for m in ['legacy','six']:
 for scope in ['all','broad']:
  d=p[p.model.eq(m)&(p.broad if scope=='broad' else True)]
  for mode in ['all','noncongeneric','phylo']:
   a=d if mode=='all' else d[d.congeneric.eq(0)]
   if mode=='phylo':a=a.dropna(subset=['phylo'])
   for y in ['jaccard','adjusted','family']:
    v=bycomp(a,y,mode=='phylo')
    if not v:continue
    # leave-one-genus-out effect on pooled component mean, same fitting scheme
    bounds=[]
    if y=='adjusted' and mode=='phylo':
     g1=a.plant_a.str.split().str[0];g2=a.plant_b.str.split().str[0]
     for genus in set(g1)|set(g2):
      u=bycomp(a[(g1!=genus)&(g2!=genus)],y,True)
      if u:bounds.append(float(np.mean(u)))
    out['pair'].append(dict(model=m,scope=scope,mode=mode,metric=y,pairs=len(a),webs=len(a[web].drop_duplicates()),plants=len(set(a.plant_a)|set(a.plant_b)),moments=moments(v),genus_range=[min(bounds),max(bounds)] if bounds else None))
  q=f[f.model.eq(m)&(f.broad if scope=='broad' else True)]
  metrics=['degree','near','alternatives','shared','standardized','any_shared','family_redundancy']
  for geo in ['island','mainland']:
   r=q[(q.geo==geo)&(q.category=='rare')]
   if r.empty:continue
   values=r.groupby('component')[metrics].mean()
   out['rare'].append(dict(model=m,scope=scope,geo=geo,n=len(r),plants=r.plant.nunique(),lands=r.land.nunique(),webs=len(r[web].drop_duplicates()),components=r.component.nunique(),means=values.mean().to_dict()))
   # Within-web rare-minus-nonrare contrast, each source weighted equally
   v=q[q.geo.eq(geo)].copy();v['rare']=v.category.eq('rare')
   b=v.groupby(web+['component','rare'])[metrics].mean().unstack('rare').dropna()
   if len(b) and (True in b.columns.get_level_values(1)) and (False in b.columns.get_level_values(1)):
    delta=b.xs(True,level=1,axis=1)-b.xs(False,level=1,axis=1)
    delta=delta.groupby('component').mean()
    out['contrasts'].append(dict(model=m,scope=scope,geo=geo,components=len(delta),metrics={k:moments(delta[k]) for k in metrics}))
  i=q[(q.geo=='island')&(q.category=='rare')];l=q[(q.geo=='mainland')&(q.category=='rare')]
  out.setdefault('matched_species',[]).append(dict(model=m,scope=scope,n=len(set(i.plant)&set(l.plant))))
(root/'moments.json').write_text(json.dumps(out,indent=2,allow_nan=False))
