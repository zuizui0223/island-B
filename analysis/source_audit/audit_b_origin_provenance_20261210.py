#!/usr/bin/env python3
"""Audit exact frozen B origin provenance loss; never emit species or island keys.
An optional recovery queue is owner-local only, not a redistribution clearance.
"""
import argparse, collections, gzip, hashlib, io, json, os, zipfile
from pathlib import Path
import pandas as pd

ARCHIVE='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
INPUTS={
'fixed/source/current/evidence/direct_only_trait_ledger.csv.gz':'9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745',
'fixed/canonical/input/chapter1_status_flora.csv.gz':'6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a',
'fixed/isolation/results/purpose_shortest_island_data.csv':'9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a',
'fixed/source/result/island_source_assignments.csv.gz':'8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44',
'fixed/source/source/gift_native_mainland_flora.csv.gz':'3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef'}
TRAITS=['flower_primary_color','floral_form','floral_symmetry']
FIELDS=('island_id','accepted_species','origin_status','endemic_status','status_conflict','n_status_rows','status_source','status_resolved','floristic_status')
SOURCE='GIFT_origin+WCVP_endemism'
LINEAGE={'status_reference','status_evidence_id','gift_status_references','origin_conflict','ref_ID','list_ID','entity_ID'}

def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def counts(x):return {str(k):int(v) for k,v in x.value_counts().items()}
def scope(x):
    sourced=x.status_source.eq(SOURCE);native=x.origin_status.eq('native');intro=x.origin_status.eq('introduced');known=native|intro
    assert set(x.status_source)<= {'',SOURCE}
    assert x.status_resolved.eq('True').equals(known)
    assert x.n_status_rows.eq('1.0').equals(sourced)
    assert x.status_conflict.eq('False').all()
    assert not (known&~sourced).any()
    assert x.loc[~native,'endemic_status'].eq('unresolved').all()
    return {'pairs':len(x),'islands':x.island_id.nunique(),'species':x.accepted_species.nunique(),
            'sourced_pairs':int(sourced.sum()),'native_pairs':int(native.sum()),'introduced_pairs':int(intro.sum()),
            'sourced_unresolved_pairs':int((sourced&~known).sum()),'no_matched_status_row_pairs':int((~sourced).sum()),
            'known_origin_pairs':int(known.sum()),'islands_with_sourced_pairs':x.loc[sourced,'island_id'].nunique(),
            'islands_with_known_origin':x.loc[known,'island_id'].nunique(),
            'islands_without_matched_status_rows':x.island_id.nunique()-x.loc[sourced,'island_id'].nunique(),
            'islands_with_native_pairs':x.loc[native,'island_id'].nunique(),
            'native_endemic_status':counts(x.loc[native,'endemic_status']),
            'raw_origin_conflict_count_identifiable':False,
            'raw_origin_conflict_pair_bounds':[0,int((sourced&~known).sum())],
            'final_status_conflict_flags_true':0,'original_reference_id_pairs_recovered':0}

def audit(archive,queue=None):
    assert sha(archive)==ARCHIVE
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert all(hashlib.sha256(z.read(p)).hexdigest()==v for p,v in INPUTS.items())
        def read(i):
            n=list(INPUTS)[i]
            return pd.read_csv(z.open(n),compression='gzip' if n.endswith('.gz') else None,dtype=str,keep_default_na=False)
        t=read(0);f=read(1);geo=read(2)
        assert list(f.columns)==list(FIELDS) and not LINEAGE.intersection(f.columns)
        # Identify which archived CSV members contain any of the original
        # reference/lineage columns. Do not read or export row values here.
        hits=[];scanned=0
        for n in z.namelist():
            if not n.endswith(('.csv','.csv.gz')):continue
            with z.open(n) as stream:
                if n.endswith('.gz'):
                    with gzip.GzipFile(fileobj=stream) as g:header=g.readline()
                else:header=stream.readline()
            cols=set(header.decode('utf-8-sig').strip().replace('"','').split(','));scanned+=1
            fields=sorted(cols&LINEAGE)
            if fields:hits.append({'member':n,'lineage_fields':fields,'island_species_pair_columns':{'island_id','accepted_species'}<=cols})
        assert not any(h['island_species_pair_columns'] and set(h['lineage_fields'])&{'status_reference','status_evidence_id','gift_status_references','ref_ID','list_ID','origin_conflict'} for h in hits)
    t=t[t.trait_name.isin(TRAITS)&t.evidence_scope.eq('species_direct')&t.evidence_quality.isin(['high','medium'])&t.normalized_value.ne('')&~t.normalized_value.str.contains('|',regex=False)]
    assert not t.duplicated(['accepted_species','trait_name']).any()
    p=t.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=TRAITS)
    assert len(p)==2234 and len(f)==1039757 and not f.duplicated(['island_id','accepted_species']).any()
    x=f[f.accepted_species.isin(p.index)].copy();n=x.groupby('island_id').accepted_species.nunique();x=x[x.island_id.isin(n[n>=30].index)]
    assert len(x)==81635 and x.island_id.nunique()==928
    g=geo[['island_id','analysis_regime']].drop_duplicates();assert not g.island_id.duplicated().any()
    x=x.merge(g,on='island_id',how='left',validate='many_to_one');assert x.analysis_regime.notna().all()
    b=scope(x);assert (b['sourced_pairs'],b['known_origin_pairs'],b['sourced_unresolved_pairs'],b['no_matched_status_row_pairs'])==(12446,9890,2556,69189)
    reg={k:scope(y) for k,y in x.groupby('analysis_regime',sort=True)}
    if queue:
        # The compact table cannot distinguish missing explicit status from
        # conflicting original GIFT statuses. Leave both unresolved.
        q=x[x.status_source.eq(SOURCE)][['island_id','accepted_species','analysis_regime','origin_status','endemic_status']].copy()
        q['review_priority']=q.origin_status.map({'native':'historically_documented_native','introduced':'historically_documented_introduced','unresolved':'recover_original_source_rows_before_adjudication'})
        q['primary_reference_status']='unrecovered';q['rights_status']='unverified'
        with queue.open('x',encoding='utf-8',newline='') as h:q.to_csv(h,index=False)
    return {'archive_sha256':ARCHIVE,'all_five_frozen_input_hashes_verified':True,'zip_crc_verified':True,'archived_csv_headers_scanned':scanned,'archived_lineage_header_hits':hits,'canonical_pairs':len(f),'frozen_reference_species':len(p),'focal':b,'by_region':reg,'canonical_status_columns':list(f.columns),'all_sourced_rows_are_single_already_collapsed_rows':True,'primary_origin_reference_ids_in_frozen_status':0,'original_raw_gift_ledger_present_in_archive':False,'owner_local_recovery_queue_rows':b['sourced_pairs'] if queue else 0,'private_queue_sha256':sha(queue) if queue else None,'new_origin_labels':0,'new_biological_fits':0,'source_permissions_certified':0,'reviewer_access_approved':False,'protected_identifiers_exported_to_git':False,'submitted':False}

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--archive',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--owner-local-queue',type=Path);a=ap.parse_args();os.umask(0o077)
    result=audit(a.archive,a.owner_local_queue)
    with a.output.open('x') as f:json.dump(result,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result,sort_keys=True))
