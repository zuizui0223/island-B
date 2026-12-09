import collections,json,zipfile,hashlib,tempfile
from pathlib import Path
import pandas as pd
import run_b_trait_evidence_tier_overlap_20261209 as prior
import run_island_b_historical_legacy_schema_recovery as legacy
from run_island_b_native_status_budget import INPUTS
from run_island_b_historical_trait_packet_audit import blob
from run_b_trait_evidence_tier_overlap_offline_20261209 import ZIP_SHA,extract_verified,sha
root=Path.cwd();arc=root/'original.zip';assert sha(arc)==ZIP_SHA
assert all(blob(Path(m.__file__))==v for m,v in prior.PINS.items())
with tempfile.TemporaryDirectory(prefix='b_review_') as tmp:
 p=Path(tmp); extract_verified(arc,p,INPUTS)
 old,(B,L)=prior.instrument(legacy,'(B,old_kept|new)')(p,root/'historical')
assert len(B)==6702 and len(L)==2871
M=set(B)-L
A='trait-source/direct_species_trait_ledger.csv.gz'; S='snapshot/chapter1_trait_ledger_direct_only.csv.gz'
expected={A:'7e86170218814abe2845da9a0282aecfdc930819b9d0c439bae8df4a0679c577',S:'d7d6a0372ce7f3ebe958047a222ae0504f01564e364f93bab360273235c6661b'}
P=collections.defaultdict(set); other=collections.defaultdict(list)
with zipfile.ZipFile(arc) as z:
 for n in (A,S):
  assert hashlib.sha256(z.read(n)).hexdigest()==expected[n]
  f=pd.read_csv(z.open(n),compression='gzip',dtype=str,keep_default_na=False)
  for r in f.to_dict('records'):
   k=r['accepted_species'],r['trait_name']
   if k not in M:continue
   t={x.strip() for x in r['source_lineages'].split('|') if x.strip() and x.strip().casefold() not in {'na','none','unknown','nan','null','unresolved'}}
   if r['normalized_value']==B[k][0] and (n!=A or json.loads(r['state_set'])==[B[k][0]]):P[k]|=t
   other[k].append({'value':r['normalized_value'],'quality':r['quality'],'tokens':sorted(t),'representation':n})
U={k for k in M if not P[k]};assert len(U)==219
out=[{'species':k[0],'trait':k[1],'state':B[k][0],'quality':B[k][1],'later_records':other[k]} for k in sorted(U) if k[1] in ('flower_primary_color','floral_form')]
assert len(out)==175
(root/'colour_form_no_pointer_private.json').write_text(json.dumps(out,indent=2))
print('ready',len(out))
