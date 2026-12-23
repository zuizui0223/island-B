"""Recover species-direct partial axes, preserve multistates, use strict external NLP concordance as a sensitivity."""
import pandas as pd,numpy as np,json,hashlib,itertools
from pathlib import Path
p=Path('v40'); axes=['flower_primary_color','floral_form','floral_symmetry']
a=pd.read_csv(p/'direct_ledger.csv.gz',low_memory=False)
a=a[a.trait_name.isin(axes)&a.quality.isin(['medium','high'])&a.normalized_value.notna()]
assert not a.duplicated(['accepted_species','trait_name']).any()
a=a.pivot(index='accepted_species',columns='trait_name',values='normalized_value')[axes];a.index=a.index.str.lower()
ref=pd.read_csv('v39_work/B3_space_v32.csv'); ref['plant']=ref.accepted_species.str.lower(); ref=ref.set_index('plant')
assert len(ref)==2214
assert (a.loc[ref.index,axes]==ref[axes]).all().all()
# NHM extracted description, no filling multi-state values; require every nonmissing flower/corolla/petal field
# to agree at normalized class, no ambiguous tokens; validate per-axis against archived single-state direct evidence.
color={v:k for k,vs in {'white':['white','whitish','cream','creamy white'],'yellow_orange':['yellow','yellowish','orange','golden yellow'],'blue_purple':['blue','bluish','purple','purplish','violet','lilac','lavender','blue-purple'],'red_pink':['red','reddish','pink','pinkish','rose'],'green_brown_inconspicuous':['green','greenish','brown','brownish']}.items() for v in vs}
forms={'campanulate':'bell_campanulate','bell-shaped':'bell_campanulate','tubular':'tubular','funnelform':'funnel_trumpet','funnel-shaped':'funnel_trumpet','bilabiate':'bilabiate','papilionaceous':'papilionaceous','urceolate':'urn_urceolate','salverform':'salverform'}
sym={'actinomorphic':'actinomorphic','zygomorphic':'zygomorphic','asymmetric':'asymmetric'}
def normalize(vals,m):
 vals=[v.strip().lower() for s in vals if pd.notna(s) for v in str(s).split(',')]
 if not vals or any(v not in m for v in vals):return None
 z={m[v] for v in vals}
 return next(iter(z)) if len(z)==1 else None
n=pd.read_csv(p/'nhm.csv',low_memory=False);n['plant']=n.taxon.str.lower();assert not n.plant.duplicated().any()
b=pd.DataFrame(index=n.plant)
b[axes[0]]=[normalize(row,color) for row in n[['flower colour','corolla colour','petal colour']].values]
b[axes[1]]=[normalize(row,forms) for row in n[['flower shape']].values]
b[axes[2]]=[normalize(row,sym) for row in n[['flower symmetry']].values]
vi=pd.read_csv(p/'island_diag.csv')
aud={}; approved=[]
for k in axes:
 z=a[k].dropna(); z=z[~z.str.contains('|',regex=False)]
 t=pd.concat([z.rename('direct'),b[k].rename('nlp')],axis=1).dropna()
 agree=int(t.direct.eq(t.nlp).sum())
 # Not independent ground truth: prior ledger may overlap literature. Conservative threshold for sensitivity only.
 aud[k]={'overlap':len(t),'agree':agree,'agreement':agree/len(t) if len(t) else None,'accepted':len(t)>=30 and agree/len(t)>=.85}
 if aud[k]['accepted']:approved.append(k)
print(aud)
# Manual species-description coding only where axis is truly absent. Do not overwrite original multi-state evidence.
manual=pd.read_csv(p/'manual.csv')
for row in manual.itertuples():
 if row.plant not in a.index:a.loc[row.plant]=[None]*3
 if pd.isna(a.at[row.plant,row.axis]):a.at[row.plant,row.axis]=row.value
a.to_csv(p/'variants_manual.csv')
c=a.copy()
for k in approved:
 c[k]=c[k].combine_first(b[k])
c.to_csv(p/'variants_nlp.csv')
orig=ref[axes].copy();orig.to_csv(p/'variants_baseline.csv')
out={'nlp_validation':aud,'archived_complete':len(ref),'manual_entries':len(manual),'manual_added':int(a.notna().sum().sum()-pd.read_csv(p/'direct_ledger.csv.gz',low_memory=False).query("trait_name in @axes and quality in ['medium','high']").normalized_value.notna().sum()),'inputs':{x:hashlib.sha256((p/x).read_bytes()).hexdigest() for x in ['direct_ledger.csv.gz','nhm.csv','manual.csv']}}
for name,s in [('baseline',orig),('manual',a),('nlp',c)]:
 complete=s.dropna()
 rows=vi.plant.isin(complete.index)
 out[name]={'island_census_rows_with_all_axes':int(rows.sum()),'positive_rows_with_all_axes':int((rows&vi.observed).sum()),'species_in_island_censuses':int(vi.loc[rows,'plant'].nunique()),'all_species_with_all_axes':len(complete)}
print(json.dumps(out,indent=2));(p/'coverage.json').write_text(json.dumps(out,indent=2)+'\n')
