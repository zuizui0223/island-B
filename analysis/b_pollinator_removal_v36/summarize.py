"""Private reduction to anonymous sufficient statistics; no source/site/species identifiers."""
from pathlib import Path
import pandas as pd, numpy as np,json,io,zipfile,hashlib
D=Path('v36')
f=pd.read_csv(D/'removals.csv'); t=pd.read_csv(D/'turnover.csv')
a=pd.read_csv('B3_space_v32.csv',keep_default_na=False).set_index('accepted_species')
pr=pd.read_csv('v32/profiles.csv')
p=Path('/workspace/scratch/ed42e5f44183/direct_ball2017_corr.zip')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='8a5d1426b2b5f2d99b1f89671dd8591993f300d43a53671a26d43825554c1ad2'
z=zipfile.ZipFile(p); q=pd.read_excel(io.BytesIO(z.read(z.namelist()[0])),header=None)
names=set(q.iloc[2,4:].dropna()); mat=names&set(a.index)
direct={'source_plants':len(names),'exact_matched':len(mat)}
for m,cols in [('legacy',['flower_primary_color','floral_form','floral_symmetry']),('six',['flower_primary_color','floral_form','floral_symmetry','petals','corolla','unit'])]:
 rare=set(pr.loc[pr.model.eq(m)&pr.rare,'profile'])
 direct[m+'_rare']=sum('/'.join(a.loc[x,cols]) in rare for x in mat)
def moments(v):
 v=np.asarray(v,float);return dict(n=len(v),sum=float(v.sum()),ss=float(v@v),positive=int((v>0).sum()),negative=int((v<0).sum()))
def contrast(q,keys,metrics,match=False):
 k=keys+['component']+(['degree'] if match else [])
 b=q.groupby(k+['rare'])[metrics].mean().unstack('rare')
 if not len(b) or not {True,False}<=set(b.columns.get_level_values(1)):return pd.DataFrame(columns=metrics),0
 diff=(b.xs(True,axis=1,level=1)-b.xs(False,axis=1,level=1)).dropna(how='all')
 # equal network weight after degree-stratum matching
 delta=diff.groupby(keys+['component']).mean()
 return delta.groupby('component').mean(),len(delta)
out={'audit':json.loads((D/'audit.json').read_text()),'direct_pollen_coverage':direct,'removal':[],'turnover':[],'matched_species':[]}
for m in ['legacy','six']:
 for scope in ['all','broad']:
  for q,name,keys,metrics in [(f,'removal',['Study_id','Network_id','year','Latitude','Longitude'],['degree','random_loss','low_degree_loss','high_weight_loss','low_excess','high_excess','order_excess','order_loss']),(t,'turnover',['Study_id','Network_id','year','next_year','Latitude','Longitude'],['partner_missing','all_partners_missing','new_partner'])]:
   d=q[q.model.eq(m)&(q.broad if scope=='broad' else True)]
   ir=d[d.geo.eq('island')&d.rare]; mr=d[d.geo.eq('mainland')&d.rare]
   out['matched_species'].append(dict(kind=name,model=m,scope=scope,shared_rare=len(set(ir.plant)&set(mr.plant))))
   for matched in [False,True]:
    vals={}
    for geo in ['island','mainland']:
     v=d[d.geo.eq(geo)]
     u=v[v.rare]; delta,w=contrast(v,keys,metrics,matched)
     vals[geo]=delta
     r=dict(model=m,scope=scope,geo=geo,degree_matched=matched,rare_rows=len(u),rare_species=u.plant.nunique(),rare_lands=u.land.nunique(),rare_sources=u.component.nunique(),contrast_webs=w,metrics={k:moments(delta[k].dropna()) for k in metrics})
     if not matched:
      # Component-equal rare levels, descriptive only; not a causal island effect.
      r['rare_mean']={k:float(vv) for k,vv in u.groupby('component')[metrics].mean().mean().dropna().items()}
     out[name].append(r)
    # contrast of contrasts; keep paired sources and independent unpaired sources distinct.
    i,l=vals['island'],vals['mainland']
    shared=i.index.intersection(l.index)
    for k in metrics:
     ii=i[k].dropna();ll=l[k].dropna(); common=ii.index.intersection(ll.index)
     out.setdefault('interaction',[]).append(dict(kind=name,model=m,scope=scope,degree_matched=matched,metric=k,paired=moments(ii.loc[common]-ll.loc[common]),island=moments(ii.drop(common)),mainland=moments(ll.drop(common))))
(D/'moments.json').write_text(json.dumps(out,indent=2,allow_nan=False))
