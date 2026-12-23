"""Private extraction of source-specific slopes; publishes no species/site/date identities."""
import argparse, hashlib, json, re
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
P=argparse.ArgumentParser();P.add_argument('--root',default='v39_work');P.add_argument('--out',default='v39/moments.json');args=P.parse_args();r=Path(args.root)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(p):
 b=p.read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
vis=r/'v35/Interaction_data.csv.gz'; flo=r/'Flower_counts.csv'; meta=r/'v35/Metadata.csv'; traits=r/'B3_space_v32.csv'
assert sha(vis)=='cde17692dc66946002e19026433d9db429357d28873a369d884941f71131db61'
assert blob(flo)=='8543e446a53f3b7cffece76e1699489e7169f7fd' and flo.stat().st_size==20315455
assert blob(meta)=='f9708e2f2b142ab2437a8be9d16e33aaefdef0ed'
def norm(s):return s.fillna('').str.strip().str.lower()
a=pd.read_csv(traits,keep_default_na=False);assert len(a)==2214
cols=['flower_primary_color','floral_form','floral_symmetry'];a['plant']=norm(a.accepted_species)
assert a.plant.is_unique
profile=a.set_index('plant')[cols].to_dict('index');profile={k:tuple(v[c] for c in cols) for k,v in profile.items()}
counts=a.groupby(cols).genus.nunique(); rarity={k:counts.loc[v]<=2 for k,v in profile.items()}
m=pd.read_csv(meta,dtype=str);parent={s:s for s in m.Study_id.unique()}
def find(s):
 while parent[s]!=s:s=parent[s]
 return s
tok={}
for s,sub in m.groupby('Study_id'):
 for col in ['DOI','Orcids']:
  for value in sub[col].dropna():
   for k in (re.findall(r'10\.\d{4,9}/[^\s;,]+',value.lower()) if col=='DOI' else re.findall(r'\d{4}-\d{4}-\d{4}-\d{3}[0-9X]',value.upper())):
    if k in tok:parent[find(s)]=find(tok[k])
    else:tok[k]=s
group={s:find(s) for s in parent}
v=pd.read_csv(vis,encoding_errors='replace',low_memory=False); f=pd.read_csv(flo,encoding_errors='replace',low_memory=False)
assert len(v)==623476 and len(f)==199692
v['date']=pd.to_datetime(v.Date,errors='coerce').dt.strftime('%Y-%m-%d')
f['date']=pd.to_datetime(f[['Year','Month','Day']],errors='coerce').dt.strftime('%Y-%m-%d')
v['year']=v.date.str[:4]; f['year']=f.date.str[:4]
v['plant']=norm(v.Plant_accepted_name);v['visitor']=norm(v.Pollinator_accepted_name);f['plant']=norm(f.Plant_species)
f['count']=pd.to_numeric(f.Flower_count,errors='coerce')
v['n']=pd.to_numeric(v.Interaction,errors='coerce')
# unique static GPS only; no mixing distinct sites under one network identifier.
site=['Study_id','Network_id','year']; key='Flower_data_merger'
g=v.dropna(subset=['Latitude','Longitude','year']).groupby(site)[['Latitude','Longitude']].nunique()
ok=g[(g.Latitude==1)&(g.Longitude==1)].reset_index()[site]
v=v.merge(ok,on=site,how='inner');f=f.merge(ok,on=site,how='inner')
v=v[v.Plant_rank.eq('SPECIES')&v.Pollinator_rank.eq('SPECIES')&v.Plant_unsure_id.eq('No')&v.Pollinator_unsure_id.eq('No')&v.n.gt(0)&v.date.notna()&v.plant.ne('')&v.visitor.ne('')]
f=f[f[key].notna()&f.date.notna()&f['count'].gt(0)&f.Units.notna()&f.Site_id.notna()&f.plant.ne('')]
# Source merger globally unique, and identical species, network and calendar date.
# Do not count survey-only flowers as zero visits.
raw_key=pd.read_csv(flo,usecols=[key],encoding_errors='replace')[key].value_counts()
f=f[f[key].map(raw_key).eq(1)]
context=['Study_id','Network_id','year','date','Site_id','Units']
f=f[~f.duplicated(context+['plant'],keep=False)]
join=site+['date','plant',key]
j=v.merge(f[join+['Site_id','Units','count']],on=join,how='inner',validate='m:1')
# Require single source Site_id/unit for plant and date; avoid splitting visitor counts across census strata
nctx=f.groupby(site+['date','plant']).size()
j=j.merge(nctx[nctx.eq(1)].rename('single').reset_index(),on=site+['date','plant'])
# no study/day with mixed protocols among retained rows
method=j.groupby(context).Sampling_method.nunique()
only=method[method.eq(1)].reset_index()[context]
j=j.merge(only,on=context)
# Source geography mapped from v35 coordinate+study/network/year; no unknown-to-mainland.
geo=pd.read_csv(r/'v35/visits.csv',usecols=['Study_id','Network_id','year','geo','land']).drop_duplicates();geo['year']=geo.year.astype(str)
geo=geo[~geo.duplicated(site,keep=False)].set_index(site).geo.to_dict()
# Full source survey context, anchored by at least one exact same-day visitor match.
# All classified flower species in the census, including those without detected visits, are available plant candidates.
fm={k:g.set_index('plant')['count'].to_dict() for k,g in f.groupby(context,sort=False)}
# Train compatible visitor pools outside held-out calendar date within same study×year,
# using all confident positive records and retaining only taxa observed on >=2 training dates.
# Compute shared recorded visitor identity, not functional equivalence.
train={}
for k,g in v.groupby(['Study_id','year'],sort=False):
 mp={}
 for (p,vi),h in g.groupby(['plant','visitor'],sort=False):
  mp.setdefault(p,{})[vi]=set(h.date)
 train[k]=mp
rows=[]; support=[]
for k,h in j.groupby(context,sort=False):
 study,net,year,date,siteid,unit=k
 samples=fm[k]; coded={p:n for p,n in samples.items() if p in profile}
 if len(coded)<2:continue
 methods=h.Sampling_method.unique();assert len(methods)==1;method=methods[0]
 pool=train[(study,year)];sets={}
 for p in samples:
  # Visitor identities documented other days; focal and alternative need ≥2 other sampled dates.
  vd=pool.get(p,{})
  days=set().union(*vd.values())-{date} if vd else set()
  if len(days)>=2:sets[p]={q for q,ds in vd.items() if ds-{date}}
 observed=h.groupby('plant').n.sum().to_dict()
 for p in coded:
  others={q:x for q,x in coded.items() if q!=p}
  near={q:x for q,x in others.items() if sum(u!=w for u,w in zip(profile[p],profile[q]))==1}
  all_other=sum(x for q,x in samples.items() if q!=p)
  # Independent-in-date visitor compatibility uses *all* flowering census plants, not just morphologically near plants.
  # Covered candidate subset only, never treating unknown visitors as incompatible.
  known={q:x for q,x in samples.items() if q!=p and q in sets}
  shared={q:x for q,x in known.items() if p in sets and (sets[p]&sets[q])}
  supply_valid=p in sets and len(known)>=2 and sum(known.values())>0
  rows.append(dict(component=group[study],study=study,geo=geo.get((study,net,year),'unknown'),ctx=str(k),focal=str((study,net,year,siteid,unit,p)),plant=p,unit=unit,method=method,rare=rarity[p],near=len(near),near_supply=sum(near.values()),other_n=len(others),focal_supply=coded[p],other_supply=all_other,coded_fraction=len(coded)/len(samples),count=observed.get(p,np.nan),coded_n=len(coded),compatible_share=sum(shared.values())/sum(known.values()) if supply_valid else np.nan,compat_coverage=sum(known.values())/all_other if supply_valid and all_other>0 else np.nan))
d=pd.DataFrame(rows);assert len(d)
# Analyses use within-focal-site and within-day context variation. Alternating projection removes two-way fixed effects.
def demean(z,g1,g2):
 z=np.asarray(z,float).copy()
 for i in range(500):
  before=z.copy()
  for g in [g1,g2]:
   n=np.bincount(g); sums=np.stack([np.bincount(g,weights=z[:,j]) for j in range(z.shape[1])],axis=1)
   z-=sums[g]/n[g,None]
  if np.max(np.abs(z-before))<1e-8:return z
 raise ValueError('demeaning not converged')
def fit(s,endpoint):
 # remove singleton fixed-effect levels iteratively
 for _ in range(100):
  keep=s.ctx.map(s.ctx.value_counts()).gt(1)&s.focal.map(s.focal.value_counts()).gt(1)
  if keep.all():break
  s=s[keep]
 if len(s)<20 or s.ctx.nunique()<4 or s.focal.nunique()<4:return None
 y=np.log(s['count']) if endpoint=='positive_visit_count' else s.compatible_share
 # date/site context already absorbs sampling period and total measured context units; focal abundance and remaining total resource still adjusted.
 X=np.column_stack([y,np.log1p(s.near),np.log(s.focal_supply),np.log1p(s.other_n),np.log1p(s.other_supply)])
 z=demean(X,pd.factorize(s.focal)[0],pd.factorize(s.ctx)[0]); x=z[:,1:]
 if np.linalg.matrix_rank(x)<x.shape[1] or np.std(x[:,0])<1e-6:return None
 beta=np.linalg.lstsq(x,z[:,0],rcond=None)[0][0]
 return float(beta),len(s),s.ctx.nunique(),s.focal.nunique()
out={'source':{'interactions':623476,'flower_counts':199692,'flower_blob':blob(flo),'visit_sha256':sha(vis),'trait_sha256':sha(traits),'trait_species':len(a),'profiles':len(counts),'rare_profiles':int((counts<=2).sum())},'audit':{'strict_join_positive_rows':len(j),'contexts_min2_coded':d.ctx.nunique(),'census_focal_rows':len(d),'rare_census_rows':int(d.rare.sum()),'rare_census_species':d[d.rare].plant.nunique(),'components':d.component.nunique(),'rare_census_components':d[d.rare].component.nunique(),'rare_island_census_rows':int((d.rare&d.geo.eq('island')).sum()),'rare_island_census_components':d[d.rare&d.geo.eq('island')].component.nunique(),'positive_focal_rows':int(d['count'].notna().sum()),'rare_positive_rows':int((d.rare&d['count'].notna()).sum()),'rare_island_positive_rows':int((d.rare&d['count'].notna()&d.geo.eq('island')).sum()),'compatible_rows':int(d.compatible_share.notna().sum()),'rare_compatible_rows':int((d.rare&d.compatible_share.notna()).sum()),'rare_island_compatible_rows':int((d.rare&d.compatible_share.notna()&d.geo.eq('island')).sum())},'fits':[]}
for scope,df in [('transect_random',d[d.method.isin(['Transect','Random_census'])]),('all_methods',d)]:
 for rarity_name,df2 in [('all',df),('rare',df[df.rare]),('nonrare',df[~df.rare])]:
  for geo_name,df3 in [('all',df2),('island',df2[df2.geo.eq('island')]),('mainland',df2[df2.geo.eq('mainland')])]:
   for endpoint in ['positive_visit_count','compatible_supply_share']:
    s=df3[df3['count'].notna()] if endpoint=='positive_visit_count' else df3[df3.compatible_share.notna()&df3.compat_coverage.ge(.5)]
    for gate in ['primary_50pct_min3','sensitivity_25pct_min2','unrestricted_coverage_min2']:
     ss=s[s.coded_fraction.ge(.5)&s.coded_n.ge(3)] if gate=='primary_50pct_min3' else (s[s.coded_fraction.ge(.25)] if gate=='sensitivity_25pct_min2' else s)
     co=[]
     for _,g in ss.groupby('component'):
      try:b=fit(g,endpoint)
      except ValueError: b=None
      if b:co.append(b)
     # anonymous sufficient stats, no source identifiers or source-specific values
     bet=[x[0] for x in co]
     out['fits'].append(dict(scope=scope,rarity=rarity_name,geo=geo_name,endpoint=endpoint,gate=gate,eligible_rows=len(ss),eligible_components=ss.component.nunique(),n=len(bet),sum=float(sum(bet)),ss=float(sum(x*x for x in bet)),positive=sum(x>0 for x in bet),fit_rows=sum(x[1] for x in co),fit_contexts=sum(x[2] for x in co)))
# descriptive measured flower census support, not abundance or visit-rate effect
out['resource_descriptives']=[]
for name,g in [('all',d),('rare',d[d.rare]),('nonrare',d[~d.rare])]:
 out['resource_descriptives'].append(dict(rarity=name,rows=len(g),mean_near=float(g.near.mean()) if len(g) else None,zero_near=float(g.near.eq(0).mean()) if len(g) else None,mean_coverage=float(g.coded_fraction.mean()) if len(g) else None))
# Direct census comparison, per context rare-minus-nonrare; no use of visit presence.
# Near supply is a measured floral-unit share in same source unit, not pollinator compatibility.
d['near_resource_share']=d.near_supply/d.other_supply.replace(0,np.nan)
out['paired_census']=[]
for gate,g in [('primary_50pct_min3',d[d.coded_fraction.ge(.5)&d.coded_n.ge(3)]),('sensitivity_25pct_min2',d[d.coded_fraction.ge(.25)]),('unrestricted_coverage_min2',d)]:
 for ge,h in [('all',g),('island',g[g.geo.eq('island')]),('mainland',g[g.geo.eq('mainland')])]:
  for endpoint in ['near','near_resource_share']:
   pairs=[]
   for _,sub in h.groupby('ctx'):
    if sub.rare.any() and (~sub.rare).any():
     x=sub[sub.rare][endpoint].mean()-sub[~sub.rare][endpoint].mean()
     if np.isfinite(x):pairs.append((sub.component.iloc[0],x))
   z=pd.DataFrame(pairs,columns=['component','diff'])
   b=z.groupby('component')['diff'].mean().tolist() if len(z) else []
   out['paired_census'].append(dict(gate=gate,geo=ge,endpoint=endpoint,contexts=len(z),n=len(b),sum=float(sum(b)),ss=float(sum(x*x for x in b)),positive=sum(x>0 for x in b)))
Path(args.out).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(json.dumps(out['audit'],indent=2))
for x in out['fits']:
 if x['n']>=3 and x['geo']=='all':print(x['scope'],x['rarity'],x['endpoint'],x['n'],x['fit_rows'],x['sum']/x['n'])
