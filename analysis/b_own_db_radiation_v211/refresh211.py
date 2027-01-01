"""Refresh field visitation profiles and the frozen v210 macro pair support.
New positive studies update named core and source-local profile independently.
No owner files sent to Actions."""
import pathlib,sys,json,gzip
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v209'))
import geography209 as g
from integrate211 import expanded,P,O
# Independent field profile and named registry; retain the old source-local networks.
n,l,reg=expanded()
q=pd.read_csv(P/'v210_owner/macro_carrier.csv.gz',low_memory=False)
cx=g.v.pool_context(n,l,reg);cx['fd']=1-cx.pool_simp
cx['context_standard']=cx.plants.ge(5)&cx.genera.ge(3)&cx.visitors.ge(8)&cx.links.ge(10)&cx.pool_classified.ge(.5)
cx['context_minimal']=cx.plants.ge(3)&cx.genera.ge(2)&cx.visitors.ge(4)&cx.links.ge(5)&cx.pool_classified.ge(.5)
b=g.v.context(n,g.v.portfolio(l,reg),3,2);cx=cx.merge(b[['island_id','genus','local_backup']],on=['island_id','genus'],how='left',validate='one_to_one').set_index(['island_id','genus'])
for t in ['fd','pool_log_visitors','pool_classified','pool_coverage','local_backup']:
 a=pd.Series(pd.MultiIndex.from_frame(q[['i','genus']]).map(cx[t]),index=q.index,dtype=float);b=pd.Series(pd.MultiIndex.from_frame(q[['j','genus']]).map(cx[t]),index=q.index,dtype=float)
 q[t]=(a+b)/2
for t in ['context_standard','context_minimal']:
 q[t]=(pd.MultiIndex.from_frame(q[['i','genus']]).map(cx[t])==True)&(pd.MultiIndex.from_frame(q[['j','genus']]).map(cx[t])==True)
q.to_csv(O/'macro_context_updated.csv.gz',index=False)
print('macro frozen minimal carrier:',len(q),'standard',int(q.context_standard.sum()),'minimal',int(q.context_minimal.sum()),flush=True)
old=json.load(gzip.open(P/'v209_owner/results.json.gz','rt'))
src=pd.read_csv(P/'v209_owner/survey_local_edges.csv.gz');a=pd.read_csv(O/'field_survey_local.csv.gz')
src=pd.concat([src,a[src.columns]],ignore_index=True)
rec=dict(old['source']);rec['Jaca2019_Lotus2024']={'positive_native_local_edges':len(a),'classified_edges':int(a.guild.ne('unresolved').sum()),'anonymous_classified_edges':int((a.guild.ne('unresolved')&~a.named).sum()),'plant_island_profiles':a.species.nunique(),'islands':a.island_id.nunique(),'surveys':a.survey.nunique()}
def new(n,reg):return src,rec
g.v.load=expanded;g.source_rows=new;g.O=O/'direct';g.O.mkdir(exist_ok=True)
g.main()
