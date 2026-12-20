"""Observed networks, frozen B v32 trait profiles. Private extraction, no raw transfer."""
import pandas as pd,numpy as np,json,hashlib,math,itertools
from pathlib import Path
from scipy.special import comb
import rdata,warnings
warnings.filterwarnings('ignore',category=UserWarning,module='rdata')
D=Path('v36')
a=pd.read_csv('B3_space_v32.csv',keep_default_na=False)
a['plant']=a.accepted_species.str.lower(); a=a.set_index('plant')
prof=pd.read_csv('v32/profiles.csv')
codes={}
for m,cols in [('legacy',['flower_primary_color','floral_form','floral_symmetry']),('six',['flower_primary_color','floral_form','floral_symmetry','petals','corolla','unit'])]:
 rare=set(prof.loc[prof.model.eq(m)&prof.rare,'profile'])
 codes[m]=a[cols].agg('/'.join,axis=1).isin(rare).to_dict()
# All original species-level verified visits in geocoded networks, not just matched plants.
d=pd.read_csv('v35/Interaction_data.csv.gz',encoding_errors='replace',low_memory=False)
assert len(d)==623476
d['year']=pd.to_datetime(d.Date,format='mixed',errors='coerce').dt.year
d['weight']=pd.to_numeric(d.Interaction,errors='coerce')
d=d[d.Plant_rank.eq('SPECIES')&d.Pollinator_rank.eq('SPECIES')&d.Plant_unsure_id.eq('No')&d.Pollinator_unsure_id.eq('No')&d.weight.gt(0)].dropna(subset=['year','Latitude','Longitude','Plant_accepted_name','Pollinator_accepted_name'])
d['plant']=d.Plant_accepted_name.str.strip().str.lower()
d['visitor']=d.Pollinator_accepted_name.str.strip().str.lower()
d['family']=d.Pollinator_family.fillna('').str.lower()
d['order']=d.Pollinator_order.fillna('').str.lower()
keys=['Study_id','Network_id','year','Latitude','Longitude']
meta=pd.read_csv('v35/visits.csv')[keys+['component','geo','land','broad']].drop_duplicates()
assert not meta.duplicated(keys).any()
d=d.merge(meta,on=keys,validate='m:1')
# EMLN source pin; exact binomial labels only, no automatic synonym/infra-specific collapse.
emln={}; emln_rows=[]
for n,expected,sha in [(60,969,'e4f046f2cce1f84b4513e79611c731fe7cda37c94be1a0dab1726b901a30ddc2'),(71,1953,'89f5acf9a746975c42583a3cd329d5aa604a9b5e5f49534bdeb5168e4fa13e2b')]:
 p=D/f'emln{n}.rda';assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
 x=next(iter(rdata.read_rda(p).values()))
 nodes=x['nodes'].pivot(index='node_id',columns='attribute',values='value').set_index('node_name')
 edges=x['interactions'].pivot(index='interaction_id',columns='attribute',values='value')
 assert len(edges)==expected and edges.layer_from.eq(edges.layer_to).all()
 types=nodes.type; aa=edges.node_from.map(types).eq('plant');bb=edges.node_to.map(types).eq('plant');assert (aa^bb).all()
 edges['plant']=np.where(aa,edges.node_from,edges.node_to)
 edges['visitor']=np.where(aa,edges.node_to,edges.node_from)
 edges['plant']=edges.plant.str.replace('_',' ',regex=False).str.lower()
 plants=set(edges.plant);matched=plants&set(a.index)
 emln[str(n)]={'links':len(edges),'plants':len(plants),'matched_exact':len(matched),'rare3':sum(codes['legacy'][p] for p in matched),'rare6':sum(codes['six'][p] for p in matched)}
# Exact random loss distribution, fraction removed; ranked removal tie probability.
def randomloss(N,k,L):
 if k>L:return 0.
 return math.prod((L-i)/(N-i) for i in range(k))
def ranked_loss(v,score,L,low=True):
 vals=sorted(score.values(),reverse=not low); cutoff=vals[L-1]
 strict={i for i,s in score.items() if (s<cutoff if low else s>cutoff)}
 tied={i for i,s in score.items() if s==cutoff}
 if not v<=strict|tied:return 0.
 return randomloss(len(tied),len(v&tied),L-len(strict))
rows=[]; repeat=[]
for key,g in d.groupby(keys):
 info=g.iloc[0]; roster=g.groupby('plant').visitor.agg(set).to_dict()
 N=g.visitor.nunique();matched=set(roster)&set(a.index)
 if len(matched)<2 or N<5:continue
 sc=g.groupby('visitor').plant.nunique().to_dict()
 wt=g.groupby('visitor').weight.sum().to_dict()
 L=N//2
 # remove full order among observed taxa (>=2 visitor species and at least one remains)
 orders={name:set(h.visitor) for name,h in g.groupby('order') if name and 2<=h.visitor.nunique()<N}
 for plant in matched:
  v=roster[plant]; k=len(v); r=randomloss(N,k,L)
  scarcity=ranked_loss(v,sc,L,True); abundant=ranked_loss(v,wt,L,False)
  of=[float(v<=s)-randomloss(N,k,len(s)) for s in orders.values()]
  for m,c in codes.items():
   rows.append([m,*key,info.component,info.geo,info.land,info.broad,plant,c[plant],k,N,r,scarcity,abundant,scarcity-r,abundant-r,float(np.mean(of)) if of else np.nan, sum(v<=s for s in orders.values())/len(orders) if orders else np.nan])
keys2=['Study_id','Network_id','Latitude','Longitude']
for key,g in d.groupby(keys2):
 yrs=sorted(g.year.unique())
 for y,z in zip(yrs,yrs[1:]):
  if z-y!=1:continue
  h=g[g.year.eq(y)];j=g[g.year.eq(z)]
  old=h.groupby('plant').visitor.agg(set).to_dict();new=j.groupby('plant').visitor.agg(set).to_dict()
  pool=set(j.visitor);lost=set(h.visitor)-pool;info=h.iloc[0]
  if not lost:continue
  # Only plant species observed both years; no inference about unobserved plants.
  for p in set(old)&set(new)&set(a.index):
   k=len(old[p]);removed=len(old[p]&lost)
   for m,c in codes.items():
    repeat.append([m,*key,y,z,info.component,info.geo,info.land,bool(info.broad and j.iloc[0].broad),p,c[p],k,removed/k,float(removed==k),float(bool(new[p]-old[p]))])
cols=['model']+keys+['component','geo','land','broad','plant','rare','degree','pool','random_loss','low_degree_loss','high_weight_loss','low_excess','high_excess','order_excess','order_loss']
f=pd.DataFrame(rows,columns=cols);f.to_csv(D/'removals.csv',index=False)
t=pd.DataFrame(repeat,columns=['model']+keys2+['year','next_year','component','geo','land','broad','plant','rare','degree','partner_missing','all_partners_missing','new_partner']);t.to_csv(D/'turnover.csv',index=False)
print('EMLN',emln)
print(f.groupby(['model','geo','rare']).agg(n=('plant','size'),species=('plant','nunique'),groups=('component','nunique'),land=('land','nunique')))
print(t.groupby(['model','geo','rare']).agg(n=('plant','size'),species=('plant','nunique'),groups=('component','nunique')))
(D/'audit.json').write_text(json.dumps({'emln':emln,'full_network_rows':len(d),'species':d.plant.nunique(),'matched_species':len(set(d.plant)&set(a.index))},indent=2))
