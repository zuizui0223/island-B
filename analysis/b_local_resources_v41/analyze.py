"""Restricted extraction. No per-species or site/date output; archived rarity only."""
import json
from itertools import product
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
from mahe_public import read,audit
C=['flower_primary_color','floral_form','floral_symmetry']
root=Path('v39_work')
a=pd.read_csv(root/'B3_space_v32.csv')
assert len(a)==2214
ref=a.groupby(C).genus.nunique().to_dict()
assert len(ref)==102 and sum(n<=2 for n in ref.values())==37
t=pd.read_csv('v40/variants_manual.csv',index_col=0).dropna(subset=C)
pools={s:tuple(frozenset(str(r[c]).split('|')) for c in C) for s,r in t.iterrows()}
def label(p):
 x={ref.get(z) for z in product(*p)}
 if None in x:return None
 y={i<=2 for i in x}
 return next(iter(y)) if len(y)==1 else None
def norm(s):return s.fillna('').str.strip().str.lower()
def bounds(p,q):
 lo=sum(not bool(a&b) for a,b in zip(p,q)); hi=sum(len(a|b)>1 for a,b in zip(p,q))
 return lo==hi==1,lo<=1<=hi
v=pd.read_csv(root/'v35/Interaction_data.csv.gz',low_memory=False,encoding_errors='replace')
f=pd.read_csv(root/'Flower_counts.csv',low_memory=False,encoding_errors='replace')
v=v[v.Study_id.eq('54_Lazaro')].copy();f=f[f.Study_id.eq('54_Lazaro')].copy()
v['date']=pd.to_datetime(v.Date,errors='coerce').dt.strftime('%Y-%m-%d')
f['date']=pd.to_datetime(f[['Year','Month','Day']],errors='coerce').dt.strftime('%Y-%m-%d')
v['plant']=norm(v.Plant_accepted_name); f['plant']=norm(f.Plant_species)
v['visits']=pd.to_numeric(v.Interaction,errors='coerce')
f['density']=pd.to_numeric(f.Flower_count,errors='coerce')
v=v[v.Plant_rank.eq('SPECIES')&v.Plant_unsure_id.eq('No')&v.visits.gt(0)&v.date.notna()&v.plant.ne('')].copy()
f=f[f.density.gt(0)&f.date.notna()&f.plant.ne('')&f.Units.eq('Reproductive Units/30 m2')].copy()
context=['Network_id','date'];k=context+['plant']
assert f.Network_id.eq(f.Site_id).all() and not f.duplicated(k).any()
gps=v.groupby('Network_id')[['Latitude','Longitude']].nunique().eq(1).all(axis=1)
assert v.groupby('Network_id').Locality.nunique().eq(1).all()
assert v.Sampling_method.eq('Transect').all()
vv=v.groupby(k).agg(visits=('visits','sum'),merger=('Flower_data_merger','first')).reset_index()
j=vv.merge(f[k+['density','Comments','Flower_data_merger']],on=k,validate='1:1')
j['same_id']=j.merger.eq(j.Flower_data_merger)
out={'reference':{'species':len(a),'profiles':len(ref),'rare_profiles':sum(n<=2 for n in ref.values())},'mallorca_join':{'census_rows':len(f),'census_contexts':f[context].drop_duplicates().shape[0],'sites':f.Network_id.nunique(),'positive_plant_contexts':len(vv),'matched_positive_plant_contexts':len(j),'identical_merger':int(j.same_id.sum()),'exact_date_rescued':int((~j.same_id).sum()),'total_matched_visits':int(j.visits.sum()),'complete_visited_species_census_contexts':0}}
for ck,g in vv.groupby(context):
 h=f[f.Network_id.eq(ck[0])&f.date.eq(ck[1])]
 out['mallorca_join']['complete_visited_species_census_contexts']+=int(set(g.plant)<=set(h.plant))
def panel(pp,static_only=False):
 labels={p:label(q) for p,q in pp.items()}
 r=vv[vv.plant.map(labels).eq(True)]; m=j[j.plant.map(labels).eq(True)]
 if static_only:
  r=r[r.Network_id.map(gps)];m=m[m.Network_id.map(gps)]
 rows=[]; census_rare=0
 for ck,h in f.groupby(context):
  if static_only and not gps.get(ck[0],False):continue
  d=h.set_index('plant').density.to_dict()
  coded={p:x for p,x in d.items() if p in pp}
  census_rare+=sum(labels.get(p)==True for p in d)
  if len(coded)<3 or len(coded)/len(d)<.5:continue
  obs=m[m.Network_id.eq(ck[0])&m.date.eq(ck[1])]
  for _,z in obs.iterrows():
   p=z.plant;den=sum(x for q,x in d.items() if q!=p)
   lo=hi=0.
   for q,x in coded.items():
    if q==p:continue
    l,u=bounds(pp[p],pp[q]);lo+=x*l;hi+=x*u
   unknown=sum(x for q,x in d.items() if q not in pp)
   # Source's two reproductive-unit types are not pooled as equivalent individual flowers.
   same=h[h.Comments.eq(z.Comments)].set_index('plant').density.to_dict()
   same_den=sum(x for q,x in same.items() if q!=p)
   same_lo=sum(x for q,x in same.items() if q!=p and q in pp and bounds(pp[p],pp[q])[0])
   rows.append(dict(site=ck[0],plant=p,visits=z.visits,density=z.density,lo=lo/den,hi=hi/den,full_hi=(hi+unknown)/den,same_unit_lo=same_lo/same_den if same_den else np.nan))
 d=pd.DataFrame(rows)
 o=dict(rare_positive_contexts=len(r),rare_positive_species=r.plant.nunique(),rare_positive_visits=int(r.visits.sum()),rare_matched_contexts=len(m),rare_matched_species=m.plant.nunique(),rare_matched_visits=int(m.visits.sum()),rare_census_rows=census_rare,primary_rare_positive_rows=len(d),primary_rare_positive_sites=0 if d.empty else d.site.nunique(),primary_rare_positive_species=0 if d.empty else d.plant.nunique(),descriptive={})
 if not d.empty:
  for c in ['lo','hi','full_hi','same_unit_lo']:
   x=d[[c,'visits']].dropna()
   o['descriptive'][c]={'n':len(x),'mean':float(x[c].mean()) if len(x) else None,'positive_only_spearman':float(spearmanr(x[c],x.visits).statistic) if len(x)>=3 and x[c].nunique()>1 and x.visits.nunique()>1 else None}
 return o
out['mallorca_join']['static_gps_sites']=int(gps.sum())
out['frozen_site_id_sensitivity']=panel(pools)
out['frozen']=panel(pools,True)
# Direct botanical disagreement: Blackstonia is radially symmetrical (rotate/open or short tube);
# both open_radial and salverform under radial symmetry are common in frozen reference.
# Centaurea's documented purple flowers contradict variable colour; red/pink or blue/purple
# both common at radial inflorescence level, but floret-vs-display symmetry unresolved;
# conservatively remove Centaurea from classified coverage rather than guess.
q=dict(pools)
q['blackstonia perfoliata']=(frozenset(['yellow_orange']),frozenset(['open_radial','salverform']),frozenset(['actinomorphic']))
q.pop('centaurea aspera',None)
out['botanical_audit']={'blackstonia_frozen_genera':ref[('yellow_orange','salverform','zygomorphic')],'blackstonia_corrected_genera':[ref[('yellow_orange',z,'actinomorphic')] for z in ['open_radial','salverform']],'centaurea_excluded_for_uncertain_display_vs_floret':True}
out['audited_site_id_sensitivity']=panel(q)
out['audited']=panel(q,True)
n=read('v41/public/mahe.xlsx');out['mahe_public']=audit(n)
n['plant']=norm(n['Plant species name'])
n['label']=n.plant.map({p:label(z) for p,z in q.items()})
out['mahe_trait_overlap']={'complete_species':n[n.plant.isin(q)].plant.nunique(),'complete_rows':int(n.plant.isin(q).sum()),'definitely_rare_species':n[n.label.eq(True)].plant.nunique(),'definitely_rare_rows':int(n.label.eq(True).sum()),'nonrare_species':n[n.label.eq(False)].plant.nunique()}
Path('v41/results.json').write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda z:z.item())+'\n')
print(json.dumps(out,indent=2,default=lambda z:z.item()))
