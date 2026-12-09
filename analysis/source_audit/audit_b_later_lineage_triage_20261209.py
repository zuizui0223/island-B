"""Owner-local source pointer triage on frozen Article B data. Only aggregate
counts may leave the authorized environment. No new biological fit or label.
Requires the pinned original archive and historical public checkout, plus the
previously verified custody replay scripts on PYTHONPATH.
"""
import argparse, collections, hashlib, json, os, re, tempfile, zipfile
from pathlib import Path
import pandas as pd
import run_b_trait_evidence_tier_overlap_20261209 as prior
import run_island_b_historical_legacy_schema_recovery as legacy
from run_island_b_historical_trait_packet_audit import TRAITS, HIST, blob, validurl
from run_island_b_native_status_budget import INPUTS
from run_b_trait_evidence_tier_overlap_offline_20261209 import ZIP_SHA, extract_verified, sha

ATOMIC='trait-source/direct_species_trait_ledger.csv.gz'
SNAPSHOT='snapshot/chapter1_trait_ledger_direct_only.csv.gz'
REVIEW='trait-source/reviewed_source_records.json'
MANIFEST='snapshot/chapter1_trait_snapshot_manifest.json'
FILES={ATOMIC:'7e86170218814abe2845da9a0282aecfdc930819b9d0c439bae8df4a0679c577',
 SNAPSHOT:'d7d6a0372ce7f3ebe958047a222ae0504f01564e364f93bab360273235c6661b',
 REVIEW:'ebb93a575a53f85bfb43f60b73431f7a3467b4ba43fe3c84620fedaaf0998499',
 MANIFEST:'5b683a4c4e1b1850663a4e48b152be9d07c72e514ca9576f7406df40d7aabf1f'}
DOI=re.compile(r'10\.\d{4,9}/\S+',re.I)
FAMILIES=set('pladias bhl dataset provider_treatment biolflor citation origin bsdb-trait-original florml-content glopl-burns-trait-compilation official-flora-treatment-content floraweb provider-treatment wfo-flora-treatment-content rothmaler baseflor ecoflora efloras florabase provider provider_compilation official-species-profile institutional_flora efloras-treatment plantnet-text url doi'.split())
def tokens(s):
    return {x.strip() for x in s.split('|') if x.strip() and x.strip().casefold() not in {'na','none','unknown','nan','null','unresolved'}}
def explicit(s):
    return (s.startswith('url:') and validurl(s[4:])) or (s.startswith('doi:') and DOI.fullmatch(s[4:]) is not None)
def family(s):
    f=s.split(':',1)[0];return f if f in FAMILIES else 'other'
def ledger(z,path,B):
    f=pd.read_csv(z.open(path),compression='gzip',dtype=str,keep_default_na=False)
    assert not f.duplicated(['accepted_species','trait_name']).any()
    D={}
    for r in f[f.trait_name.isin(TRAITS)].to_dict('records'):
        k=r['accepted_species'],r['trait_name']
        if k not in B:continue
        assert r['quality'] in ('high','medium')
        if path==ATOMIC:
            assert r['resolution_status']=='resolved' and r['selected_quality']==r['quality']
            exact=json.loads(r['state_set'])==[B[k][0]] and r['normalized_value']==B[k][0]
        else:
            assert r['evidence_scope']=='direct'
            exact=r['normalized_value']==B[k][0]
        D[k]={'state':r['normalized_value'],'quality':r['quality'],'same_state':exact,
              'same_quality':r['quality']==B[k][1],'tokens':tokens(r['source_lineages'])}
    return D
def candidate_sets(D):
    s={k for k,r in D.items() if r['same_state'] and r['tokens']}
    return s,{k for k in s if D[k]['same_quality']}
def source_review(records,B):
    assert len(records)==326
    floral=[r for r in records if r['trait_name'] in TRAITS];assert len(floral)==69
    accepted=[];bad=[];focal=0
    for r in floral:
        assert r['review_status']=='accepted_direct_statement' and r['quality']=='high'
        assert r['genus_rule_training_allowed'] is False and r['cultivar_status'] in ('natural_populations','species_database_record')
        k=(r['accepted_species'],r['trait_name'])
        if k not in B:continue
        focal+=1
        if not all(str(r.get(f,'')).strip() for f in ('source_lineage','source_excerpt','reviewer','review_date','record_id','name_match_method')) or not validurl(r.get('source_url','')):
            bad.append('incomplete');continue
        if not str(r.get('source_citation','')).strip():bad.append('missing_citation');continue
        if r['normalized_value']!=B[k][0]:bad.append('different_state');continue
        accepted.append((k,r))
    return floral,focal,accepted,bad
def fixture():
    assert explicit('doi:10.1234/example') and explicit('url:https://example.org/a')
    assert not explicit('dataset:example') and not explicit('url:broken')
    assert tokens('abc| |unknown|abc|def')=={'abc','def'}
    assert candidate_sets({'x':{'same_state':True,'same_quality':False,'tokens':{'url:https://example.org'}}})==({'x'},set())

def run(archive,hist,receipt,queue=None):
    fixture();assert sha(archive)==ZIP_SHA
    assert sha(receipt)=='fd73a7edc75c05a95fb9b2b2fca26bf5588d2bb4fc985bccc99137d90af23d7b'
    orig=json.loads(receipt.read_bytes())
    assert all(blob(Path(m.__file__))==h for m,h in prior.PINS.items())
    # Reproduce only the locator membership required for this new crosswalk;
    # do not repeat the previous package audit or historic API calls.
    with tempfile.TemporaryDirectory(prefix='b-private-triage-') as tmp:
        root=Path(tmp);extract_verified(archive,root,INPUTS)
        fn=prior.instrument(legacy,'(B, old_kept|new, old_kept|rev, stage["legacy_exact_state"])')
        old,(B,L,R,old_state)=fn(root,hist)
    assert old['union_old_and_legacy_exact_state_quality_locator']==orig['legacy_locator_tier']
    assert old['union_old_and_legacy_row_review']==orig['legacy_individual_review_tier']
    assert len(B)==6702 and len(L)==2871 and len(R)==285
    U=set(B);M=U-L;sp={s for s,t in U};st=lambda q:prior.stats(q,sp)
    with zipfile.ZipFile(archive) as z:
        assert all(hashlib.sha256(z.read(p)).hexdigest()==h for p,h in FILES.items())
        a=ledger(z,ATOMIC,B);s=ledger(z,SNAPSHOT,B)
        manifest=json.loads(z.read(MANIFEST))
        assert manifest['source_workflow_run_id']=='34191508045' and manifest['source_artifact_name']=='source-scale-batch-integration-34191508045'
        floral,focal,accepted,bad=source_review(json.loads(z.read(REVIEW)),B)
    A,Aq=candidate_sets(a);S,Sq=candidate_sets(s)
    assert (len(A),len(Aq),len(S),len(Sq))==(6463,6003,5909,4602)
    X=A|S;Q=Aq|Sq
    shared={k for k in Aq&Sq if a[k]['tokens']&s[k]['tokens']};disjoint=(Aq&Sq)-shared
    rev={k for k,r in accepted};revq={k for k,r in accepted if r['quality']==B[k][1]}
    linked={k for k,r in accepted if any(k in q and r['source_lineage'] in D[k]['tokens'] for D,q in ((a,A),(s,S)))}
    ptr={k:set().union(*(D[k]['tokens'] for D,q in ((a,A),(s,S)) if k in q)) for k in U}
    urls={k for k in M if any(explicit(t) for t in ptr[k])}
    families={f:len({k for k in M if any(family(t)==f for t in ptr[k])}) for f in sorted({family(t) for k in M for t in ptr[k]})}
    p1=M&rev;p2=(M&shared)-p1;p3=(M&Q)-p1-p2;p4=(M&X)-p1-p2-p3;p5=M-p1-p2-p3-p4
    groups={'archived_later_cited_review_matches_state':p1,'both_ledgers_exact_state_quality_shared_token':p2,'one_or_more_exact_state_quality_pointer':p3,'state_only_pointer_quality_differs':p4,'no_exact_state_pointer_or_review_record':p5}
    assert sum(map(len,groups.values()))==len(M)==3831 and set().union(*groups.values())==M
    if queue is not None:
        # Private-only row-level review queue: do not commit or publish.
        rev_by=collections.defaultdict(list)
        for k,r in accepted:rev_by[k].append(str(r['record_id']))
        with queue.open('x',encoding='utf-8') as f:
            for name,ks in groups.items():
                for k in sorted(ks):
                    f.write(json.dumps({'species':k[0],'trait':k[1],'frozen_state':B[k][0],'frozen_quality':B[k][1],'priority_group':name,
                      'exact_state_lineage_candidates':sorted(ptr[k]),'review_record_ids':sorted(rev_by[k]),
                      'atomic_state':a.get(k,{}).get('state',''),'snapshot_state':s.get(k,{}).get('state',''),
                      'atomic_quality':a.get(k,{}).get('quality',''),'snapshot_quality':s.get(k,{}).get('quality','')},ensure_ascii=False)+'\n')
    return {'reference_cells':len(U),'reference_species':len(sp),'original_locator_cells':st(L),'original_no_locator_cells':st(M),
      'source_members_sha256':FILES,'archive_sha256':ZIP_SHA,'historical_commit':HIST,'snapshot_source_run':34191508045,
      'original_locator_receipt_reproduced':True,'source_representation_is_not_independent_replication':True,
      'all':{'atomic_state_pointer':st(A),'atomic_state_quality_pointer':st(Aq),'snapshot_state_pointer':st(S),'snapshot_state_quality_pointer':st(Sq),
        'either_state_pointer':st(X),'either_state_quality_pointer':st(Q),'both_state_quality':st(Aq&Sq),
        'both_state_quality_shared_exact_lineage_token':st(shared),'both_state_quality_disjoint_lineage_tokens':st(disjoint),
        'historical_locator_or_later_state_quality_pointer':st(L|Q),'historical_locator_or_later_state_pointer':st(L|X)},
      'missing_original_locator':{'atomic_state_pointer':st(M&A),'atomic_state_quality_pointer':st(M&Aq),'snapshot_state_pointer':st(M&S),'snapshot_state_quality_pointer':st(M&Sq),
        'snapshot_additional_state_pointer':st(M&(S-A)), 'snapshot_additional_state_quality_pointer':st(M&(Sq-Aq)),
        'either_state_pointer':st(M&X),'either_state_quality_pointer':st(M&Q),'both_state_quality_shared_exact_lineage_token':st(M&shared),
        'both_state_quality_disjoint_lineage_tokens':st(M&disjoint),'historical_legacy_state_only_candidates_before_exclusions':st(M&old_state),
        'with_explicit_url_or_doi_among_state_matches':st(urls),'lineage_family_cell_counts_overlapping':families,'priority_partition':{n:st(q) for n,q in groups.items()}},
      'archived_later_review':{'all_archived_records':326,'floral_records':len(floral),'focal_floral_rows':focal,'matching_cited_rows':len(accepted),'matching_cited_unique_cells':st(rev),
        'also_quality_match':st(revq),'lineage_token_match_to_later_state':st(linked),'new_to_historical_locator_tier':st(M&rev),'excluded_focal_records_by_reason':dict(collections.Counter(bad))},
      'private_queue_created':queue is not None,'private_queue_rows':len(M) if queue is not None else 0,
      'new_original_selected_lineage_cells_certified':0,'new_redistribution_permission_cells_certified':0,'protected_identifiers_exported':False,'new_trait_labels':0,'new_biological_fits':0,
      'limits':'Later representations share a source campaign; matching tokens are retrieval leads, not verified historical selections, independent evidence, current source access or rights. Archived reviews are recorded decisions, not fresh source or human verification. No frozen values changed.'}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('archive','historical','prior-receipt','output'):p.add_argument('--'+n,type=Path)
    p.add_argument('--owner-local-queue',type=Path);p.add_argument('--test-only',action='store_true');args=p.parse_args();fixture()
    if not args.test_only:
        os.umask(0o077);assert all((args.archive,args.historical,args.prior_receipt,args.output)) and not args.output.exists()
        q=run(args.archive,args.historical,args.prior_receipt,args.owner_local_queue)
        args.output.write_text(json.dumps(q,indent=2,sort_keys=True,allow_nan=False)+'\n')
        print('Complete; aggregate output only.')
