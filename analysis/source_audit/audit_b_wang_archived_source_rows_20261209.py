"""Authenticate historical Wang Data S2 extraction; export aggregate only.
Not a fresh raw Rdata readback, original selected-source proof or rights audit.
"""
import argparse, ast, collections, hashlib, json, os, subprocess, tempfile, zipfile
from pathlib import Path
import pandas as pd
import run_b_trait_evidence_tier_overlap_20261209 as prior
import run_island_b_historical_legacy_schema_recovery as legacy
from run_island_b_historical_trait_packet_audit import HIST, blob
from run_island_b_native_status_budget import INPUTS
from run_island_b_historical_legacy_schema_recovery import EXCLUSION_FILE, exclusion_match
from run_b_trait_evidence_tier_overlap_offline_20261209 import ZIP_SHA, extract_verified, sha
T='floral_symmetry'; W='dataset:dryad.ghx3ffbrh:v7:upstream-row-lineage-unmapped'
A='trait-source/direct_species_trait_ledger.csv.gz'; AH='7e86170218814abe2845da9a0282aecfdc930819b9d0c439bae8df4a0679c577'
P='data/v2/staging/traits/open_web_pilot/wang_2023_symmetry_checkpoint_20260811/'
N='wang_2023_symmetry_'; MAN=N+'checkpoint_manifest_20260811.json'; SEL=N+'selection_audit_20260811.csv.gz'; E=N+'evidence_20260811.csv.gz'; AU=N+'independent_audit_20260811.csv.gz'; PROD='src/island_v2/wang_2023_symmetry_checkpoint.py'
MAP={'RadSymmetry':'actinomorphic','BiSymmetry':'zygomorphic'}; PASS='selected_family_validated_species_row'
def verify(h,rel):
 p=h/rel; assert blob(p)==subprocess.check_output(['git','-C',str(h),'rev-parse','HEAD:'+rel],text=True).strip(); return p
def read(p):return pd.read_csv(p,dtype=str,keep_default_na=False)
def run(archive,hist,queue=None):
 assert sha(archive)==ZIP_SHA and subprocess.check_output(['git','-C',str(hist),'rev-parse','HEAD'],text=True).strip()==HIST
 assert all(blob(Path(m.__file__))==v for m,v in prior.PINS.items())
 with tempfile.TemporaryDirectory(prefix='b-wang-private-') as tmp:
  root=Path(tmp);extract_verified(archive,root,INPUTS)
  orig,(B,L)=prior.instrument(legacy,'(B,old_kept|new)')(root,hist)
 assert len(B)==6702 and len(L)==2871
 U={s for s,t in B if t==T};M={s for s in U if (s,T) not in L};assert len(U)==2234 and len(M)==964
 files={n:verify(hist,P+n) for n in (MAN,SEL,E,AU)};m=json.loads(files[MAN].read_text())
 for n in (SEL,E,AU):assert sha(files[n])==m['output_hashes'][n]
 assert m['source_rdata_sha256']=='c381206d3f99825fc766e66425a123cea055682432e448358727ecf831d5c45b' and m['guardrails']['upstream_row_lineage_available'] is False
 prod=verify(hist,PROD);tree=ast.parse(prod.read_text());funcs=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in ('_text','_id','_source_excerpt')];assert len(funcs)==3
 ns={'pd':pd,'hashlib':hashlib};exec(compile(ast.Module(body=funcs,type_ignores=[]),str(prod),'exec'),ns)
 sel=read(files[SEL]);ev=read(files[E]);au=read(files[AU])
 assert len(sel)==279877 and not sel.source_row.duplicated().any() and sel.selection_reason.value_counts().to_dict()==m['counts']['selection_reasons']
 assert sel.raw_symmetry.map(MAP).eq(sel.normalized_value).all()
 ss=sel[sel.selection_reason.eq(PASS)].set_index('accepted_species',drop=False);ee=ev.set_index('accepted_species',drop=False)
 assert len(ss)==len(ee)==28083 and ss.index.is_unique and ee.index.is_unique and set(ss.index)==set(ee.index)
 assert ss.family.eq(ss.master_family).all() and ev.trait_name.eq(T).all() and ev.quality.eq('medium').all() and ev.evidence_scope.eq('species_direct').all()
 for s,r in ss.iterrows():
  e=ee.loc[s];assert e.normalized_value==r.normalized_value and e.source_record_id=='wang2023-symmetry:'+ns['_id'](r.source_row,s,r.raw_symmetry) and e.source_excerpt==ns['_source_excerpt'](r)
 assert len(au)==1636 and au.accepted_correct.eq('true').sum()==1601 and not au.accepted_species.duplicated().any()
 for r in au.itertuples(index=False):
  e=ee.loc[r.accepted_species];s=ss.loc[r.accepted_species];assert r.candidate_id==e.source_record_id and r.normalized_value==e.normalized_value and r.source_excerpt==r.exact_supporting_quote==e.source_excerpt and r.accepted_correct==str(s.normalized_value==s.existing_direct_value).lower()
 ex=read(verify(hist,EXCLUSION_FILE)).to_dict('records');selected=set(ss.index)&U;excluded={s for s in selected if exclusion_match(ee.loc[s].to_dict(),ex)}
 with zipfile.ZipFile(archive) as z:
  assert hashlib.sha256(z.read(A)).hexdigest()==AH;a=pd.read_csv(z.open(A),compression='gzip',dtype=str,keep_default_na=False)
 a=a[a.trait_name.eq(T)&a.accepted_species.isin(U)];assert not a.accepted_species.duplicated().any()
 ptr={r.accepted_species for r in a.itertuples() if W in r.source_lineages.split('|') and json.loads(r.state_set)==[B[(r.accepted_species,T)][0]] and r.normalized_value==B[(r.accepted_species,T)][0]}
 qptr={r.accepted_species for r in a.itertuples() if r.accepted_species in ptr and r.quality==B[(r.accepted_species,T)][1]}
 sizes=sel[sel.accepted_species.isin(U)].groupby('accepted_species').size();unique=set(sizes[sizes.eq(1)].index);dups=set(sizes.index)-unique
 dd=sel[sel.accepted_species.isin(unique)].set_index('accepted_species',drop=False)
 match={s for s in unique if dd.at[s,'normalized_value']==B[(s,T)][0]};diff=unique-match;usable=(match&selected)-excluded;sameq={s for s in usable if B[(s,T)][1]=='medium'}
 positive=set(au.loc[au.accepted_correct.eq('true'),'accepted_species'])&usable;note={s for s in unique if dd.at[s,'note1'].strip() or dd.at[s,'note2'].strip()};note2={s for s in unique if dd.at[s,'note2'].strip()};dataset={s for s in selected if ee.at[s,'source_lineage']==W}
 def desc(K):
  return {'cells':len(K),'unique_exact_species':len(K&unique),'duplicate_species':len(K&dups),'absent':len(K-set(sizes.index)),'same_state':len(K&match),'different_state':len(K&diff),'gate_selected':len(K&selected),'historical_excluded':len(K&excluded),'gate_selected_same_state':len(K&usable),'gate_selected_same_state_and_quality':len(K&sameq),'gate_selected_positive_archived_crosscheck':len(K&positive),'same_state_with_note':len(K&match&note),'same_state_with_note2':len(K&match&note2),'gate_selected_same_state_dataset_token':len(K&usable&dataset),'same_state_reasons':dict(collections.Counter(dd.at[s,'selection_reason'] for s in K&match)),'different_state_reasons':dict(collections.Counter(dd.at[s,'selection_reason'] for s in K&diff))}
 if queue:
  with queue.open('x') as f:
   for s in sorted(M):f.write(json.dumps({'species':s,'frozen_state':B[(s,T)][0],'frozen_quality':B[(s,T)][1],'later_atomic_wang_pointer':s in ptr,'source_status':'unique' if s in unique else 'duplicate' if s in dups else 'absent','source_state':dd.at[s,'normalized_value'] if s in unique else '', 'source_row':dd.at[s,'source_row'] if s in unique else '', 'selection_reason':dd.at[s,'selection_reason'] if s in unique else '', 'gate_selected_match':s in usable},ensure_ascii=False)+'\n')
 return {'historical_commit':HIST,'archive_sha256':ZIP_SHA,'frozen_reference_cells':6702,'symmetry_cells':2234,'original_locator_tier_reproduced':True,'historical_members':{n:{'git_blob':blob(p),'sha256':sha(p)} for n,p in files.items()},'historical_producer_git_blob':blob(prod),'later_atomic_member_sha256':AH,'reported_raw_rdata_sha256_not_newly_read':m['source_rdata_sha256'],'source_rows_authenticated':len(sel),'selected_evidence_rows_reconciled':len(ev),'crosscheck_rows_reconciled':len(au),'crosscheck_positive':1601,'all_frozen_symmetry':desc(U),'historical_locator_symmetry':desc(U-M),'no_historical_locator_symmetry':desc(M),'atomic_wang_pointer':desc(ptr),'atomic_wang_pointer_without_historical_locator':desc(ptr&M),'atomic_wang_state_quality_pointer_without_historical_locator':desc(qptr&M),'no_historical_locator_no_atomic_wang_pointer':desc(M-ptr),'source_compilation_not_upstream_observation':True,'source_rdata_new_byte_readback':False,'new_original_selected_lineage_cells_certified':0,'new_redistribution_permission_cells_certified':0,'new_trait_labels':0,'new_biological_fits':0,'protected_identifiers_exported':False,'private_queue_rows':len(M) if queue else 0}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 for n in ('archive','historical','output','queue'):p.add_argument('--'+n,type=Path,required=n!='queue')
 a=p.parse_args();os.umask(0o077);assert not a.output.exists();q=run(a.archive,a.historical,a.queue);a.output.write_text(json.dumps(q,sort_keys=True,indent=2)+'\n');print(json.dumps(q,sort_keys=True))
