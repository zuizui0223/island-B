#!/usr/bin/env python3
"""Owner-local origin-provenance census and optional recovered-ledger reconciliation.
No new status, empirical fit, rights decision, or original-source certification.
The optional recovery inputs must be separately authenticated by their custodian.
"""
import argparse, hashlib, io, json, os, re, zipfile
from pathlib import Path
import pandas as pd
ARCHIVE='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
MEMBERS={
 'fixed/canonical/input/chapter1_status_flora.csv.gz':'6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a',
 'fixed/source/current/evidence/direct_only_trait_ledger.csv.gz':'9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745',
 'fixed/isolation/results/purpose_shortest_island_data.csv':'9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a',
 'fixed/source/result/island_source_assignments.csv.gz':'8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44',
 'fixed/source/source/gift_native_mainland_flora.csv.gz':'3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef'}
TRAITS=['flower_primary_color','floral_form','floral_symmetry'];K=['island_id','accepted_species'];SRC='GIFT_origin+WCVP_endemism'
STATUS={'native','introduced','unresolved'}
PROVENANCE_FIELDS={'status_reference','status_evidence_id','gift_status_references','origin_conflict','endemism_basis','endemism_scope'}
def sha(b):return hashlib.sha256(b).hexdigest()
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):return pd.read_csv(p,dtype=str,keep_default_na=False)
def count(s):return {str(k):int(v) for k,v in s.value_counts().items()}
def clean(frame):
 f=frame.copy().fillna('')
 for c in K:f[c]=f[c].astype(str).str.strip()
 assert f[K].ne('').all().all()
 return f

def compact_audit(f):
 assert not f.duplicated(K).any() and set(f.origin_status)<=STATUS
 assert set(f.status_source)<= {'',SRC}
 sourced=f.status_source.eq(SRC);known=f.origin_status.ne('unresolved')
 assert (known<=sourced).all() and f.loc[~sourced,'origin_status'].eq('unresolved').all()
 assert f.status_resolved.eq('True').eq(known).all()
 assert f.status_conflict.eq('False').all()
 assert f.loc[sourced,'n_status_rows'].eq('1.0').all() and f.loc[~sourced,'n_status_rows'].eq('').all()
 n=int((sourced&~known).sum())
 return {'pairs':len(f),'islands':int(f.island_id.nunique()),'species':int(f.accepted_species.nunique()),
 'origin_counts':count(f.origin_status),'endemic_counts':count(f.endemic_status),'floristic_counts':count(f.floristic_status),
 'sourced_pairs':int(sourced.sum()),'source_absent_pairs':int((~sourced).sum()),'sourced_unresolved_pairs':n,
 'sourced_islands':int(f.loc[sourced,'island_id'].nunique()),'resolved_islands':int(f.loc[known,'island_id'].nunique()),
 'sourced_species':int(f.loc[sourced,'accepted_species'].nunique()),'resolved_species':int(f.loc[known,'accepted_species'].nunique()),
 'compact_conflict_true':0,'compact_source_rows_per_sourced_pair':1,
 'possible_hidden_cross_source_origin_conflicts_bound':[0,n]}

def flag(x):
 v=str(x).strip().lower();assert v in ('true','false','1','0');return v in ('true','1')
def collapse_raw(raw):
 # Faithful reimplementation of pinned collapse_gift_origin's origin/reference rules.
 out=[]
 for (i,s),g in clean(raw).groupby(K,sort=True):
  origins=set(g.origin_status.astype(str).str.strip().str.lower())&{'native','introduced'}
  refs='|'.join(sorted({str(v).strip() for v in g.status_reference if str(v).strip()}))
  out.append({'island_id':i,'accepted_species':s,'origin_status':next(iter(origins)) if len(origins)==1 else 'unresolved',
   'origin_conflict':len(origins)>1,'gift_status_references':refs,'gift_endemic_claim':bool(g.endemic_status.str.lower().eq('endemic').any()),
   'gift_nonendemic_claim':bool(g.endemic_status.str.lower().eq('nonendemic').any())})
 return pd.DataFrame(out)

def reconcile(compact,resolved,raw=None):
 # Require exact full pre-collapsed roster, not a focal-only convenience subset.
 f=compact[compact.status_source.eq(SRC)].copy();r=clean(resolved)
 assert not r.duplicated(K).any() and len(r)==len(f)
 assert set(r.origin_status)<=STATUS and r.status_source.eq(SRC).all()
 j=f.merge(r,on=K,how='outer',indicator=True,suffixes=('_frozen','_recovered'),validate='one_to_one')
 assert j._merge.eq('both').all()
 for col in ('origin_status','endemic_status','status_source'):
  assert j[col+'_frozen'].eq(j[col+'_recovered']).all(),col
 conflicts=r.origin_conflict.map(flag)
 assert r.loc[conflicts,'origin_status'].eq('unresolved').all()
 pattern=re.compile(r'ref_ID=([0-9]+);list_ID=([0-9]+);entity_ID=([0-9]+)')
 tokens=r.gift_status_references.str.split('|')
 complete=tokens.map(lambda x:bool(x) and all(pattern.fullmatch(v) is not None for v in x))
 q={'full_sourced_pair_roster_exact':True,'frozen_origin_and_endemism_exact':True,'recovered_pairs':len(r),'cross_source_origin_conflicts_recovered':int(conflicts.sum()),
    'pairs_with_nonempty_reference_union':int(r.gift_status_references.ne('').sum()),'pairs_with_all_reference_tokens_parsable':int(complete.sum()),
    'source_row_level_states_reconciled':False}
 if raw is not None:
  x=collapse_raw(raw);assert len(x)==len(r)
  y=x.merge(r,on=K,how='outer',indicator=True,suffixes=('_raw','_resolved'),validate='one_to_one');assert y._merge.eq('both').all()
  for c in ('origin_status','gift_status_references'):
   assert y[c+'_raw'].eq(y[c+'_resolved']).all(),c
  for c in ('origin_conflict','gift_endemic_claim','gift_nonendemic_claim'):
   assert y[c+'_raw'].eq(y[c+'_resolved'].map(flag)).all(),c
  q.update(source_row_level_states_reconciled=True,source_rows=len(raw))
 return q

def fixture():
 # Two original lists can conflict while the later generic compact flag is false.
 raw=pd.DataFrame([['i','Species a','native','unresolved','ref_ID=1;list_ID=1;entity_ID=1'],['i','Species a','introduced','unresolved','ref_ID=2;list_ID=2;entity_ID=1']],columns=K+['origin_status','endemic_status','status_reference'])
 r=collapse_raw(raw);r['endemic_status']='unresolved';r['status_source']=SRC
 f=r[K+['origin_status','endemic_status','status_source']].copy();f['status_conflict']='False';f['status_resolved']='False';f['n_status_rows']='1.0'
 assert r.origin_conflict.iloc[0] and f.status_conflict.iloc[0]=='False'
 assert reconcile(f,r,raw)['cross_source_origin_conflicts_recovered']==1
 bad=r.copy();bad['origin_status']='native'
 try:reconcile(f,bad,raw)
 except AssertionError:pass
 else:raise AssertionError('mismatched recovered status was accepted')
 assert len(r.gift_status_references.iloc[0].split('|'))==2

def run(archive,resolved=None,raw=None):
 fixture();assert digest(archive)==ARCHIVE
 with zipfile.ZipFile(archive) as z:
  assert z.testzip() is None
  for n,h in MEMBERS.items():assert sha(z.read(n))==h
  a=list(MEMBERS)
  def rd(i):return pd.read_csv(io.BytesIO(z.read(a[i])),compression='gzip' if a[i].endswith('.gz') else None,dtype=str,keep_default_na=False)
  f=rd(0);l=rd(1);geo=rd(2)
  # Header inventory only; no raw rows from other members are exported.
  import gzip
  hits=[];scanned=0
  for n in z.namelist():
   if not n.endswith(('.csv','.csv.gz')):continue
   with z.open(n) as g:
    h=(gzip.GzipFile(fileobj=g) if n.endswith('.gz') else g).readline().decode('utf-8-sig').strip()
   scanned+=1
   cols=set(next(__import__('csv').reader([h])))
   if PROVENANCE_FIELDS&cols:hits.append({'member':n,'fields':sorted(PROVENANCE_FIELDS&cols)})
  assert not hits
 assert len(f)==1039757 and f.island_id.nunique()==4505
 full=compact_audit(f)
 t=l[l.trait_name.isin(TRAITS)&l.evidence_scope.eq('species_direct')&l.evidence_quality.isin(['high','medium'])&l.normalized_value.ne('')&~l.normalized_value.str.contains('|',regex=False)]
 assert not t.duplicated(['accepted_species','trait_name']).any()
 p=t.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=TRAITS);assert len(p)==2234
 focal=f[f.accepted_species.isin(p.index)];n=focal.groupby('island_id').accepted_species.nunique();focal=focal[focal.island_id.isin(n[n>=30].index)].copy()
 assert len(focal)==81635 and focal.island_id.nunique()==928
 focal=focal.merge(geo[['island_id','analysis_regime']].drop_duplicates(),on='island_id',validate='many_to_one');assert len(focal)==81635
 q={'archive_sha256':ARCHIVE,'all_five_input_hashes_verified':True,'archive_crc_verified':True,'csv_headers_scanned':scanned,'original_origin_provenance_fields_found_in_csv_headers':hits,
 'frozen_reference_species':2234,'full_compact':full,'focal_compact':compact_audit(focal),'focal_regions':{k:compact_audit(v) for k,v in focal.groupby('analysis_regime')},
 'historical_resolved_ledger_available':resolved is not None,'historical_raw_ledger_available':raw is not None,
 'recovered_ledger_reconciliation':None,'original_selected_origin_sources_certified':0,'original_source_licences_certified':0,'new_status_labels':0,'new_biological_fits':0,'protected_identifiers_exported':False}
 if resolved is not None:q['recovered_ledger_reconciliation']=reconcile(f,resolved,raw)
 return q
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--test-only',action='store_true');p.add_argument('--authorized-local-inputs',action='store_true');p.add_argument('--archive',type=Path);p.add_argument('--output',type=Path);p.add_argument('--resolved',type=Path);p.add_argument('--resolved-sha256');p.add_argument('--raw',type=Path);p.add_argument('--raw-sha256');a=p.parse_args();fixture()
 if not a.test_only:
  os.umask(0o077);assert a.authorized_local_inputs and os.environ.get('GITHUB_ACTIONS','').lower()!='true' and a.archive and a.output and not a.output.exists()
  assert (a.resolved is None)==(a.resolved_sha256 is None) and (a.raw is None)==(a.raw_sha256 is None) and (a.raw is None or a.resolved is not None)
  for f,h in ((a.resolved,a.resolved_sha256),(a.raw,a.raw_sha256)):
   if f:assert digest(f)==h
  q=run(a.archive,read(a.resolved) if a.resolved else None,read(a.raw) if a.raw else None)
  with a.output.open('x') as f:json.dump(q,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
  print('Origin custody audit passed; aggregate only')
