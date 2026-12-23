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

# Write diagnostic data locally; source records are public, derived classifications private.
di=[]
for k,h in j.groupby(context,sort=False):
 study,net,year,date,siteid,unit=k
 if geo.get((study,net,year),'unknown')!='island':continue
 ss=fm[k];obs=h.groupby('plant').n.sum().to_dict()
 for plant,n in ss.items():
  di.append(dict(study=study,ctx=str(k),plant=plant,known=plant in profile,rare=rarity.get(plant,False),n=n,observed=plant in obs))
df=pd.DataFrame(di)
df.to_csv('v40/island_diag.csv',index=False)
print(df.groupby('study').agg(contexts=('ctx','nunique'),species=('plant','nunique'),rows=('plant','size'),known=('known','sum'),rare=('rare','sum'),observed=('observed','sum')))
print(df[~df.known].groupby('plant').agg(rows=('plant','size'),observed=('observed','sum'),studies=('study','nunique')).sort_values('observed',ascending=False).head(75).to_string())
