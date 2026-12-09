"""Owner-local BIOLFLOR/FloraWeb source-field audit; export aggregate only."""
import argparse,ast,collections,hashlib,json,os,re,tempfile,zipfile
from pathlib import Path
import pandas as pd
import run_b_trait_evidence_tier_overlap_20261209 as prior
import run_island_b_historical_legacy_schema_recovery as legacy
from run_island_b_historical_trait_packet_audit import blob,TRAITS
from run_island_b_native_status_budget import INPUTS
from run_b_trait_evidence_tier_overlap_offline_20261209 import ZIP_SHA,extract_verified,sha
A='trait-source/direct_species_trait_ledger.csv.gz';S='snapshot/chapter1_trait_ledger_direct_only.csv.gz'
MEMBERS={A:'7e86170218814abe2845da9a0282aecfdc930819b9d0c439bae8df4a0679c577',S:'d7d6a0372ce7f3ebe958047a222ae0504f01564e364f93bab360273235c6661b'}
PAT=re.compile(r'biolflor:floraweb:(name-use-id:[0-9]+|accepted-species:[0-9a-f]{24}):trait:(blumentyp_nach_kugler_1970|floral_form)')
def parse(t):
 m=PAT.fullmatch(t)
 if not m:raise ValueError('unmapped BIOLFLOR lineage')
 return m.groups()
def counts(scope,p,q):
 own={k for k in scope if p.get(k) and k[1]=='floral_form'};other={k for k in scope if p.get(k) and k[1]!='floral_form'}
 found=own|other
 return {'provider_pointer':len(found),'form_feature_candidate':len(own),'form_feature_and_quality':len(own&q),'other_trait_only':len(other),'other_trait_and_quality':len(other&q),'by_token_kind':dict(collections.Counter(kind for k in found for kind in {parse(t)[1] for t in p[k]}))}
def fixture():
 t='biolflor:floraweb:name-use-id:123:trait:blumentyp_nach_kugler_1970'
 assert parse(t)==('name-use-id:123','blumentyp_nach_kugler_1970')
 assert counts({('a','floral_form'),('a','floral_symmetry')},{('a','floral_form'):{t},('a','floral_symmetry'):{t}},{('a','floral_form')})['other_trait_only']==1

def run(archive,historical,queue=None):
 fixture();assert sha(archive)==ZIP_SHA;assert all(blob(Path(m.__file__))==h for m,h in prior.PINS.items())
 with tempfile.TemporaryDirectory(prefix='b-biolflor-private-') as tmp:
  root=Path(tmp);extract_verified(archive,root,INPUTS)
  old,(B,L)=prior.instrument(legacy,'(B,old_kept|new)')(root,historical)
 assert len(B)==6702 and len(L)==2871 and old['union_old_and_legacy_exact_state_quality_locator']['cells']==2871
 M=set(B)-L;assert len(M)==3831
 importer=historical/'analysis/prepare_scale_trait_source_packages_20260808.py'
 tree=ast.parse(importer.read_text());fn=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='_floraweb_form');namespace={};exec(compile(ast.Module(body=[fn],type_ignores=[]),str(importer),'exec'),namespace)
 mapper=namespace['_floraweb_form'];assert mapper('Scheibenblumen, Nektar offen')=='open_radial' and mapper('Lippenblumen')=='bilabiate'
 P={};Q={};full=collections.defaultdict(set)
 with zipfile.ZipFile(archive) as z:
  for n in (A,S):
   assert hashlib.sha256(z.read(n)).hexdigest()==MEMBERS[n]
   f=pd.read_csv(z.open(n),compression='gzip',dtype=str,keep_default_na=False);assert not f.duplicated(['accepted_species','trait_name']).any()
   P[n]={};Q[n]=set()
   for r in f.to_dict('records'):
    k=(r['accepted_species'],r['trait_name'])
    if k not in M or r['normalized_value']!=B[k][0]:continue
    if n==A and json.loads(r['state_set'])!=[B[k][0]]:continue
    t={x.strip() for x in r['source_lineages'].split('|') if x.strip()};full[k]|=t
    if r['quality']==B[k][1]:Q[n].add(k)
    p={x for x in t if x.startswith('biolflor:')}
    if p:
     for x in p:parse(x)
     P[n][k]=p
 scope=set(P[A])|set(P[S]);assert len(scope)==559
 union={k:P[A].get(k,set())|P[S].get(k,set()) for k in scope}
 matched={k for k in scope if k[1]=='floral_form'};atomic=set(P[A]);bad=scope-matched
 explicit={k for k in matched if any(parse(t)[1]=='blumentyp_nach_kugler_1970' for t in union[k])};alias_only=matched-explicit
 def no_other(k):return all(t.startswith('biolflor:') for t in full[k])
 ids={parse(t)[0] for k in scope for t in union[k]}
 if queue:
  with queue.open('x',encoding='utf-8') as f:
   for k in sorted(scope):
    f.write(json.dumps({'species':k[0],'trait':k[1],'frozen_state':B[k][0],'frozen_quality':B[k][1],'biolflor_atomic_tokens':sorted(P[A].get(k,set())),'biolflor_snapshot_tokens':sorted(P[S].get(k,set())),'other_family_tokens':sorted(t for t in full[k] if not t.startswith('biolflor:'))},ensure_ascii=False)+'\n')
 return {'reference_cells':len(B),'historical_locator_cells':len(L),'complement_cells':len(M),'scope_cells':len(scope),'scope_species':len({k[0] for k in scope}),'distinct_floraweb_name_use_ids':sum(i.startswith('name-use-id:') for i in ids),'distinct_accepted_species_hashes':sum(i.startswith('accepted-species:') for i in ids),'form_numeric_locator_cells':sum(any(parse(t)[0].startswith('name-use-id:') for t in union[k]) for k in matched),'form_hash_only_cells':sum(all(parse(t)[0].startswith('accepted-species:') for t in union[k]) for k in matched),'representation_counts':{n:counts(scope,P[n],Q[n]) for n in (A,S)},'combined':counts(scope,union,Q[A]|Q[S]),'by_trait':{t:counts({k for k in scope if k[1]==t},union,Q[A]|Q[S]) for t in TRAITS},'form_explicit_kugler_token_cells':len(explicit),'form_generic_alias_only_cells':len(alias_only),'atomic_form_cells':len(atomic&matched),'snapshot_only_form_cells':len(matched-atomic),'other_trait_without_alternative_family':sum(no_other(k) for k in bad),'biolflor_only_family_cells':sum(no_other(k) for k in scope),'form_cells_biolflor_only_family':sum(no_other(k) for k in matched),'atomic_form_by_frozen_category':dict(collections.Counter(B[k][0] for k in atomic&matched)),'historical_importer_git_blob':blob(importer),'historical_mapping_scope':'Kugler flower type -> floral_form only; functional display categories not necessarily individual corolla morphology; generic alias needs raw source verification','archive_sha256':ZIP_SHA,'member_sha256':MEMBERS,'original_selected_lineage_cells_certified':0,'redistribution_permission_cells_certified':0,'new_trait_labels':0,'new_biological_fits':0,'protected_identifiers_exported':False}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 for n in ('archive','historical','queue','output'):p.add_argument('--'+n,type=Path)
 p.add_argument('--test-only',action='store_true');a=p.parse_args();fixture()
 if not a.test_only:
  os.umask(0o077);assert a.archive and a.historical and a.output and not a.output.exists();q=run(a.archive,a.historical,a.queue);a.output.write_text(json.dumps(q,sort_keys=True,indent=2)+'\n');print(json.dumps(q,sort_keys=True))
