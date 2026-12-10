#!/usr/bin/env python3
"""Reconcile the 18 manually reviewed cases to the exact earlier private queue.
The source observations are manual, not independently or automatically validated.
Emit anonymous counts only, never the selected rows or a new origin label.
"""
import argparse, collections, hashlib, json, os, zipfile
from pathlib import Path
import pandas as pd
QUEUE='41c8ebb831da3a92cc2fb1533e02deff40d2d4730a224cc7f810ff4155089654'
PUBLIC='043edabc43682b5bd149a50b324c634473774dc49a73430ac7cd90f99568907b'
NOTES='fe2b817a433d0895aa4525893c36dced437c46b397d8d5cb2efcf0c9d5bdaaa3'
K=['island_id','accepted_species']
EXPLICIT={'native','introduced'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def states(x):
    v=set(x)
    if 'row_conflict' in v or EXPLICIT<=v:return 'conflict'
    if 'native' in v:return 'native'
    if 'introduced' in v:return 'introduced'
    return 'unresolved'
def count(x):return {str(k):int(v) for k,v in x.value_counts().items()}
def run(queue,public,notes):
    assert (sha(queue),sha(public),sha(notes))==(QUEUE,PUBLIC,NOTES)
    q=pd.read_csv(queue,dtype=str,keep_default_na=False);assert len(q)==212
    d=pd.read_csv(notes,dtype=str,keep_default_na=False);assert len(d)==18 and d.case_id.is_unique
    x=q.groupby(K).candidate.agg(states).rename('expanded').reset_index()
    y=q[q.strict_name.eq('True')].groupby(K).candidate.agg(states).rename('strict').reset_index()
    z=q[K+['origin_status','analysis_regime']].drop_duplicates();assert not z.duplicated(K).any()
    x=x.merge(y,on=K,how='left').merge(z,on=K,validate='one_to_one')
    new=x[x.strict.isin(EXPLICIT)&x.origin_status.eq('unresolved')]
    bad=x[x.expanded.isin(EXPLICIT)&x.origin_status.isin(EXPLICIT)&x.expanded.ne(x.origin_status)]
    assert len(new)==len(bad)==9
    selected=pd.concat([new.assign(group='new'),bad.assign(group='discordant')])
    review=selected.merge(q,on=K,suffixes=('','_queue'),validate='one_to_many')
    review=review[review.group.eq('discordant')|review.strict_name.eq('True')]
    assert len(review)==18
    cols=['group','species_orig','species_update','list_ID','ref_ID','candidate','origin_status','analysis_regime','strict_name']
    j=review.merge(d,on=cols,validate='one_to_one');assert len(j)==18
    assert j.status_adopted.eq('no').all() and j.rights_cleared.eq('no').all() and j.original_selected_gift_reference_recovered.eq('no').all()
    b=j[j.group.eq('discordant')];n=j[j.group.eq('new')]
    same_binomial=b.species_orig.str.split().str[:2].str.join(' ').eq(b.species_update)
    suffix=b.apply(lambda r:r.species_orig[len(r.species_update):].strip(),axis=1)
    assert same_binomial.all() and suffix.ne('').all() and not suffix.str.contains(r'\b(?:subsp|ssp|var|forma|cf|aff)\.?\b',case=False,regex=True).any()
    with zipfile.ZipFile(public) as a:
        assert a.testzip() is None
        s=pd.read_csv(a.open('species_data.csv'),dtype=str,keep_default_na=False)
        l=pd.read_csv(a.open('island_data.csv'),dtype=str,keep_default_na=False)
    v=s.merge(l,on='list_ID',validate='many_to_one')
    # Check public metadata rows, not a biological or historical source independence test.
    keys=['list_ID','ref_ID','species_orig','species_update']
    focal=v.merge(j[keys],on=keys,validate='many_to_one')
    assert len(focal)==18 and not focal.duplicated(keys).any()
    w=j.merge(focal,on=keys,validate='one_to_one');assert len(w)==18
    qld=w[w.review_disposition.eq('regional_introduced_opposes_provider_native')]
    assert len(qld)==6 and qld.status_APC.eq('introduced').all() and qld.candidate.eq('native').all() and qld.origin_status.eq('introduced').all()
    qref=qld.ref_ID.unique();assert len(qref)==1
    p=v[v.ref_ID.eq(qref[0])];contrary=(p.native.eq('1')&p.naturalized.eq('0')&p.status_APC.eq('introduced'))
    assert (len(p),int(contrary.sum()))==(2435,230)
    return {'source_queue_sha256':QUEUE,'source_public_zip_sha256':PUBLIC,'private_manual_review_sha256':NOTES,'exact_previous_queue_reconstructed':True,'manual_source_observations_not_automated':True,'reviewed_pairs':len(j),'new_candidate_pairs_reviewed':len(n),'discordant_pairs_reviewed':len(b),'cited_original_source_text_read_pairs':int(j.cited_source_text_read.eq('yes').sum()),'cited_original_source_text_unavailable_pairs':int(j.cited_source_text_read.eq('no').sum()),'new_candidate_dispositions':count(n.review_disposition),'discordance_dispositions':count(b.review_disposition),'discordant_raw_binomial_exact_with_authorship_suffix':int(same_binomial.sum()),'regional_introduced_contradicts_provider_native_pairs':len(qld),'one_public_reference_all_rows':len(p),'same_reference_native_but_APC_introduced_rows':int(contrary.sum()),'new_candidate_region_counts':count(n.analysis_regime),'new_candidates_tropical':int(n.analysis_regime.eq('tropical').sum()),'new_labels_adopted':0,'new_biological_fits':0,'historical_origin_source_ids_recovered':0,'rights_cleared':False,'reviewer_access_approved':False,'primary_pdf_page_image_verification_complete':False,'protected_case_rows_exported_to_git':False}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('queue','public','notes','output'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();os.umask(0o077);assert not a.output.exists()
    v=run(a.queue,a.public,a.notes);a.output.write_text(json.dumps(v,sort_keys=True,indent=2)+'\n');print(json.dumps(v,sort_keys=True))
