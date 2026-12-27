"""Verify collection artifact and build the three files to commit before modelling."""
import hashlib,json,sys,shutil
from pathlib import Path
import pandas as pd
src,out=map(Path,sys.argv[1:3]);runid=int(sys.argv[3]);review=Path(sys.argv[4])
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
checks=dict((part[1].strip(),part[0]) for l in (src/'SHA256SUMS').read_text().splitlines() if (part:=l.split(maxsplit=1)))
required={'hosts.csv','host_records.csv','candidate_union.csv','queries.csv','audit.json'}
assert set(checks)==required
for f,h in checks.items():assert sha(src/f)==h,f
q=json.loads((src/'audit.json').read_text());assert q['complete'] and q['targets']==145
ev=pd.read_csv(src/'host_records.csv',dtype=str);assert len(ev)==q['explicit_evidence_records'] and ev.uid.is_unique
assert ev.isolate_key.notna().all() and ev.id_type.isin(['strain','isolate']).all()
assert ev.nod.isin(['True','False']).all()
queries=pd.read_csv(src/'queries.csv');assert queries.new_records.sum()==q['source_unique_records']
assert queries.admitted.sum()==len(ev)
assert sum(len(x.split('|')) for x in queries['query'])==q['queries']
keys=['genus','rhizobia'];T=ev.groupby(keys).isolate_key.nunique().rename('strains').to_frame()
T['nod_strains']=ev[ev.nod.eq('True')].groupby(keys).isolate_key.nunique()
T=T.fillna(0).astype(int).reset_index()
h=pd.read_csv(src/'hosts.csv');pd.testing.assert_frame_equal(T,h)
old=pd.read_csv(review);om=dict(zip(old.genus,old.rhizobia.str.split('|').map(set)))
nm=h[h.strains.ge(2)].groupby('genus').rhizobia.agg(set).to_dict()
assert q['admitted_target_genera']==len(nm) and sorted(set(nm)-set(om))==q['novel_target_genera']
um={g:om.get(g,set())|nm.get(g,set()) for g in set(om)|set(nm)}
u=pd.read_csv(src/'candidate_union.csv');assert u.genus.is_unique
assert um==dict(zip(u.genus,u.rhizobia.str.split('|').map(set)))
out.mkdir(parents=True,exist_ok=True);shutil.copyfile(src/'hosts.csv',out/'frozen_hosts.csv')
shutil.copyfile(src/'candidate_union.csv',out/'frozen_union.csv')
m={'collection_complete':True,'collection_run_id':runid,'hosts_sha256':sha(out/'frozen_hosts.csv'),'union_sha256':sha(out/'frozen_union.csv'),
   'artifact_hashes':checks,'review_sha256':sha(review),'audit':q}
(out/'frozen_manifest.json').write_text(json.dumps(m,indent=2)+'\n')
print('V107_FREEZE_VALIDATED',json.dumps(q))
