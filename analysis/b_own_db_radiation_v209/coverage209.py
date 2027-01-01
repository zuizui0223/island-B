"""Outcome-blind prioritization of missing measured visitor profiles using v208
fixed species-pair carrier. Private target species not published. Aggregate only."""
import pathlib,sys,json,collections
import pandas as pd
R=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(R))
from geography209 import v,profile,mix,P,O
n,l,reg=v.load()
core=l.assign(label=l.visitor_key,guild=l.visitor_key.map(reg).fillna('unresolved'),source='Named',survey='Named')
sur=pd.read_csv(O/'survey_local_edges.csv.gz')
p=mix(profile(core,2)+profile(sur,2))
q=pd.read_csv(P/'v208_owner/pair_carrier.csv.gz',low_memory=False)
q=q[q.origin.eq('oceanic')&~q.conspecific&q.climate_res.notna()].copy()
ids=q.island_id.str.split('|',expand=True);q['ia']=ids[0];q['ib']=ids[1]
q['a']=[(i,s) in p for i,s in zip(q.ia,q.sa)];q['b']=[(i,s) in p for i,s in zip(q.ib,q.sb)]
q['missing']=2-q.a.astype(int)-q.b.astype(int);q['context']=q.fd.notna()
cross=pd.read_csv(P/'v207_owner/origin_crosswalk.csv').set_index('island_id').geo_entity.to_dict()
out={};targets=[]
for name,w in [('distinct',q),('strict',q[q.strict])]:
 rows={}
 for arch,g in w.groupby('block'):
  c=g[g.context];rows[arch]={'climate_pairs':len(g),'context_pairs':len(c),'both_profiles':int(c.missing.eq(0).sum()),'one_profile_missing':int(c.missing.eq(1).sum()),'two_profiles_missing':int(c.missing.eq(2).sum()),'one_missing_context_any':int(g.missing.eq(1).sum()),'no_context':int((~g.context).sum())}
  for a in c[c.missing.eq(1)].itertuples():
   island,species=(a.ib,a.sb) if a.a else (a.ia,a.sa);targets.append((name,arch,island,cross.get(island),species))
 out[name]=rows
t=pd.DataFrame(targets,columns=['scope','archipelago','island_id','island','species']).groupby(['scope','archipelago','island_id','island','species'],dropna=False).size().rename('unlockable_pairs').reset_index().sort_values('unlockable_pairs',ascending=False)
t.to_csv(O/'private_target_priority.csv.gz',index=False)
out['target_summary']={scope:{'unique_species_island_targets':len(g),'max_pairs_unlocked_by_one_profile':int(g.unlockable_pairs.max())} for scope,g in t.groupby('scope')}
(R/'coverage_summary.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
