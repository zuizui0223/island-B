"""Private extraction of source-specific slopes; publishes no species/site/date identities."""
import argparse, hashlib, json, re
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
P=argparse.ArgumentParser();P.add_argument('--root',default='v39_work');P.add_argument('--out',default='v40/moments.json');args=P.parse_args();r=Path(args.root)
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
from itertools import product
from functools import lru_cache
reference={tuple(k):bool(z<=2) for k,z in counts.items()}
out={'coverage':json.loads(Path('v40/coverage.json').read_text()),'analysis':[]}
def moments(vals):
 vals=list(map(float,vals));return dict(n=len(vals),sum=sum(vals),ss=sum(v*v for v in vals))
for panel in ['baseline','manual','nlp']:
 t=pd.read_csv(f'v40/variants_{panel}.csv',index_col=0).dropna(subset=cols)
 pools={s:tuple(frozenset(str(r[c]).split('|')) for c in cols) for s,r in t.iterrows()}
 label={}
 for s,p in pools.items():
  labels={reference.get(v,None) for v in product(*p)}
  if len(labels)==1 and None not in labels:label[s]=labels.pop()
 @lru_cache(maxsize=200000)
 def distance(s,q):
  ps,qs=pools[s],pools[q]
  dmin=sum(not bool(a&b) for a,b in zip(ps,qs))
  dmax=sum(len(a|b)>1 for a,b in zip(ps,qs))
  return int(dmin==dmax==1),int(dmin<=1<=dmax)
 rows=[]
 for k,h in j.groupby(context,sort=False):
  study,net,year,date,siteid,unit=k
  samples=fm[k];coded={s:n for s,n in samples.items() if s in pools}
  if len(coded)<2:continue
  obs=h.groupby('plant').n.sum().to_dict()
  vp=train[(study,year)];sets={}
  for p in samples:
   vd=vp.get(p,{})
   days=set().union(*vd.values())-{date} if vd else set()
   if len(days)>=2:sets[p]={q for q,ds in vd.items() if ds-{date}}
  for p,n in coded.items():
   # Full census uncertainty: unknown species potentially near, not treated as non-neighbours.
   other=sum(x for q,x in samples.items() if q!=p)
   l=u=ln=un=0.
   for q,x in coded.items():
    if q==p:continue
    dl,du=distance(p,q);l+=dl*x;u+=du*x;ln+=dl;un+=du
   miss=sum(x for q,x in samples.items() if q not in coded)
   known={q:x for q,x in samples.items() if q!=p and q in sets}
   compatible=p in sets and len(known)>=2 and sum(known.values())/other>=.5
   rows.append(dict(component=group[study],geo=geo.get((study,net,year),'unknown'),ctx=str(k),plant=p,rare=label.get(p,None),coverage=len(coded)/len(samples),coded=len(coded),near_lo=ln,near_hi=un,share_lo=l/other,share_hi=u/other,full_hi=(u+miss)/other,observed=p in obs,compatible=compatible,possible_rare=any(reference.get(x)==True for x in product(*pools[p]))))
 d=pd.DataFrame(rows)
 for g,df in [('all',d),('island',d[d.geo.eq('island')]),('mainland',d[d.geo.eq('mainland')])]:
  for gate,s in [('primary',df[df.coverage.ge(.5)&df.coded.ge(3)]),('sensitivity25',df[df.coverage.ge(.25)]),('min2',df)]:
   rr=s[s.rare.eq(True)];nn=s[s.rare.eq(False)]
   # Identified contrasts of interval-valued response: rare lower minus nonrare upper to rare upper minus nonrare lower.
   pairs=[]
   for ck,sub in s.groupby('ctx'):
    a=sub[sub.rare.eq(True)];b=sub[sub.rare.eq(False)]
    if a.empty or b.empty:continue
    pairs.append(dict(component=sub.component.iloc[0],near_lo=a.near_lo.mean()-b.near_hi.mean(),near_hi=a.near_hi.mean()-b.near_lo.mean(),share_lo=a.share_lo.mean()-b.share_hi.mean(),share_hi=a.share_hi.mean()-b.share_lo.mean(),full_lo=a.share_lo.mean()-b.full_hi.mean(),full_hi=a.full_hi.mean()-b.share_lo.mean()))
   pairsdf=pd.DataFrame(pairs)
   ms={}
   if len(pairsdf):
    cg=pairsdf.groupby('component').mean(numeric_only=True)
    ms={k:moments(cg[k])|{'negative_components':int((cg[k]<0).sum())} for k in cg}
   out['analysis'].append(dict(panel=panel,geo=g,gate=gate,contexts=s.ctx.nunique(),census_rows=len(s),coded_mean=float(s.coverage.mean()) if len(s) else None,rare_rows=len(rr),rare_species=rr.plant.nunique(),rare_sources=rr.component.nunique(),rare_positive=int(rr.observed.sum()),rare_compatible=int(rr.compatible.sum()),nonrare_rows=len(nn),unresolved_rows=len(s)-len(rr)-len(nn),possible_rare_rows=int(s.possible_rare.sum()),paired_contexts=len(pairs),paired_components=pairsdf.component.nunique() if len(pairsdf) else 0,moments=ms))
 print(panel,[(x['geo'],x['rare_rows'],x['rare_positive'],x['paired_contexts']) for x in out['analysis'] if x['panel']==panel and x['gate']=='primary'],flush=True)
Path(args.out).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
