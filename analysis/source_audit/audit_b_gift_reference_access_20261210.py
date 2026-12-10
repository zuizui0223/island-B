#!/usr/bin/env python3
"""Owner-local GIFT primary-reference inventory; no checklist or focal IDs in aggregate.
The optional review CSV is private and does not confer source/reviewer rights.
"""
import argparse, collections, hashlib, io, json, os, re, zipfile
from pathlib import Path
import pandas as pd
ARCHIVE='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
TRANSPORT='2692aab1dcf57a6f48a1e140c1fd0ec3cb78566f33041681014856dcb806d2d1'
MEMBERS={
 'fixed/source/current/evidence/direct_only_trait_ledger.csv.gz':'9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745',
 'fixed/canonical/input/chapter1_status_flora.csv.gz':'6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a',
 'fixed/isolation/results/purpose_shortest_island_data.csv':'9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a',
 'fixed/source/result/island_source_assignments.csv.gz':'8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44',
 'fixed/source/source/gift_native_mainland_flora.csv.gz':'3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef',
 'fixed/source/source/gift_eligible_mainland_lists.csv':'1ed775a6788c42232d255ea988e2db1c757a153fbd09e2e424b1097354ee91ef',
 'fixed/source/source/gift_source_pool_manifest.json':'8e8f6676327dc24f150226f09de8f726ec4e02d18b962815767125749ed0c8cd'}
PUBLIC={
 'lists.json':('7fc5cd6e1375c99a5ced62093247388d8fa2b5d091c2eec9235a1b6f7c386a33','81bf90dda0eb5e95b48c41a9c00f1eb3fa316474547c30ddc021c7a4a8a505a5',3859),
 'references.json':('98da2d6cdc5af8e2ea193bc56b01eec90d9acf707138bca6ba090cb14c4f9894','05965ad25bd95b9a4edf68f33923dcfc991020442ec67b2cf13b5daa68f3926e',951)}
TRAITS=('flower_primary_color','floral_form','floral_symmetry')
KEYS=('list_ID','entity_ID','ref_ID','taxon_ID','reference_type','subset','geo_entity')
def sha(b):return hashlib.sha256(b).hexdigest()
def file_sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def canon(s):
 s=str(s).strip()
 return str(int(s.split('.')[0])) if re.fullmatch(r'[0-9]+(?:\.0+)?',s) else ''
def norm(d,cols):
 d=d[list(cols)].copy().fillna('')
 for k in cols:d[k]=d[k].map(canon if k.endswith('_ID') else lambda x:str(x).strip())
 return d.drop_duplicates()
def run(archive,transport,queue=None):
 assert file_sha(archive)==ARCHIVE and file_sha(transport)==TRANSPORT
 with zipfile.ZipFile(archive) as z:
  assert z.testzip() is None
  assert all(sha(z.read(k))==v for k,v in MEMBERS.items())
  paths=list(MEMBERS)
  def read(i):return pd.read_csv(io.BytesIO(z.read(paths[i])),compression='gzip' if paths[i].endswith('.gz') else None,dtype=str,keep_default_na=False)
  l=read(0);f=read(1);geo=read(2);a=read(3);c=read(4);g=read(5)
  assert json.loads(z.read(paths[6]))['gift_version']=='3.2'
 x=l[l.trait_name.isin(TRAITS)&l.evidence_scope.eq('species_direct')&l.evidence_quality.isin(['high','medium'])&l.normalized_value.ne('')&~l.normalized_value.str.contains('|',regex=False)]
 assert not x.duplicated(['accepted_species','trait_name']).any()
 p=x.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=list(TRAITS));assert len(p)==2234
 f=f[f.accepted_species.isin(p.index)];assert not f.duplicated(['island_id','accepted_species']).any()
 n=f.groupby('island_id').accepted_species.nunique();f=f[f.island_id.isin(n[n>=30].index)]
 assert f.island_id.nunique()==928 and len(f)==81635 and set(f.island_id)<=set(geo.island_id)
 a=a[a.island_id.isin(f.island_id)&a.source_mode.eq('geo_k5')&a.source_rank.astype(int).between(1,5)]
 assert len(a)==4640 and not a.duplicated(['island_id','source_rank']).any() and a.entity_ID.nunique()==300
 c=c[c.entity_ID.isin(a.entity_ID)&c.work_species.isin(p.index)].copy()
 assert len(c)==36689 and c.list_ID.nunique()==321 and not c.duplicated(['list_ID','work_species']).any()
 g=g[g.list_ID.isin(c.list_ID)].copy();assert len(g)==321 and g.ref_ID.nunique()==74
 with zipfile.ZipFile(transport) as z:
  assert z.testzip() is None and set(z.namelist())=={'lists.json','references.json','transport-manifest.json'}
  m=json.loads(z.read('transport-manifest.json'))
  assert m['gift_version_requested']=='3.2' and m['public_endpoints_only'] and not m['focal_ids_sent'] and not m['species_records_retrieved'] and not m['rights_cleared']
  data={}
  for k,(old_hash,projected_hash,nrows) in PUBLIC.items():
   s=m['files'][k];b=z.read(k)
   assert s['original_response_sha256']==s['prior_20261206_sha256']==old_hash and s['prior_response_exact']
   assert sha(b)==s['sha256']==projected_hash and len(b)==s['bytes']
   data[k]=pd.DataFrame(json.loads(b));assert len(data[k])==s['rows']==s['restriction_field_present']==nrows
 live=data['lists.json'].rename(columns={'type':'reference_type'})
 raw=g.merge(live.astype(str),on='list_ID',how='left',suffixes=('_old','_new'),validate='one_to_one')
 raw_mismatch={k:int((raw[k+'_old']!=raw[k+'_new']).sum()) for k in KEYS[1:]}
 old=norm(g,KEYS);new=norm(live,(*KEYS,'restricted'))
 assert not old.list_ID.duplicated().any() and not new[new.list_ID.isin(old.list_ID)].list_ID.duplicated().any()
 matched=old.merge(new,on=list(KEYS),how='inner',validate='one_to_one');assert len(matched)==321
 ref=norm(data['references.json'],('ref_ID','taxon_ID','ref_long','restricted'))
 ref=ref[ref.ref_ID.isin(old.ref_ID)].copy()
 assert ref.ref_ID.nunique()==74 and len(ref)==74 and ref.ref_long.ne('').all()
 assert not ref.ref_ID.duplicated().any()
 j=matched.merge(ref,on=['ref_ID','taxon_ID'],how='left',validate='many_to_one',suffixes=('_list','_ref'))
 assert len(j)==321 and j.ref_long.notna().all()
 assert j.restricted_list.isin(['0','1']).all() and j.restricted_ref.isin(['0','1']).all()
 assert not j.ref_ID.eq('').any()
 jc=c.merge(j[['list_ID','entity_ID','ref_ID','restricted_list','restricted_ref']],on=['list_ID','entity_ID'],how='inner',validate='many_to_one');assert len(jc)==36689
 by_ref=ref[['ref_ID','ref_long','restricted']].rename(columns={'restricted':'reference_restricted_flag'}).copy()
 by_ref['list_count']=by_ref.ref_ID.map(j.groupby('ref_ID').list_ID.nunique())
 by_ref['carrier_rows']=by_ref.ref_ID.map(jc.groupby('ref_ID').size())
 by_ref['list_restricted_flags']=by_ref.ref_ID.map(j.groupby('ref_ID').restricted_list.agg(lambda x:'|'.join(sorted(set(x)))))
 by_ref['reference_types']=by_ref.ref_ID.map(j.groupby('ref_ID').reference_type.agg(lambda x:'|'.join(sorted(set(x)))))
 by_ref['same_citation_ref_count']=by_ref.ref_long.map(by_ref.ref_long.value_counts())
 by_ref['citation_contains_url']=by_ref.ref_long.str.contains(r'https?://',regex=True)
 by_ref['citation_contains_doi_token']=by_ref.ref_long.str.contains(r'10\.\d{4,9}/',regex=True)
 by_ref['source_rights_status']='not_verified'
 by_ref['reviewer_access_status']='not_authorized'
 by_ref['citation_review_status']='same_version_metadata_only; primary_reference_review_pending'
 assert len(by_ref)==74 and int(by_ref.carrier_rows.sum())==36689 and int(by_ref.list_count.sum())==321
 if queue:
  # Selected source bibliography, not a redistributable/public data file.
  # No list IDs, regions, species names, or occurrence rows.
  with queue.open('x',encoding='utf-8',newline='') as h:
   by_ref.sort_values(['ref_long','ref_ID']).to_csv(h,index=False)
 def vc(series):return {str(k):int(v) for k,v in series.value_counts().items()}
 return {'status':'owner_local_same_version_citation_and_access_flag_inventory','source_archive_sha256':ARCHIVE,'transport_zip_sha256':TRANSPORT,'source_transport_run':48484649942,'source_transport_artifact':16372390785,'all_seven_historical_member_hashes_verified':True,'frozen_reference_species':2234,'eligible_islands':928,'focal_pairs':81635,'source_assignment_rows':4640,'source_entities':300,'donor_lists':321,'donor_carrier_rows':36689,'distinct_reference_ids':74,'public_response_exact_20261206':True,'public_metadata':m['files'],'raw_pre_normalization_mismatches':raw_mismatch,'extended_list_matches_after_historical_normalization':len(matched),'reference_taxon_exact_list_matches':len(j),'reference_restricted_flags':vc(ref.restricted),'list_restricted_flags':vc(j.restricted_list),'carrier_reference_restricted_flags':vc(jc.restricted_ref),'carrier_list_restricted_flags':vc(jc.restricted_list),'list_reference_flag_disagreements':int((j.restricted_list!=j.restricted_ref).sum()),'distinct_literal_bibliography_texts':int(ref.ref_long.nunique()),'duplicate_text_groups':int((ref.ref_long.value_counts()>1).sum()),'reference_ids_in_duplicate_text_groups':int((by_ref.same_citation_ref_count>1).sum()),'reference_ids_with_url_token':int(by_ref.citation_contains_url.sum()),'reference_ids_with_doi_token':int(by_ref.citation_contains_doi_token.sum()),'reference_type_counts':vc(by_ref.reference_types),'historical_reference_text_byte_identity_verified':False,'original_archive_contains_restriction_flags':False,'primary_source_review_complete':False,'private_author_bibliography_rows':len(by_ref) if queue else 0,'private_author_bibliography_sha256':file_sha(queue) if queue else None,'source_licences_verified':0,'reviewer_access_approved':False,'rights_cleared':False,'protected_identifiers_exported_to_git':False,'focal_ids_sent_to_provider':False,'species_records_retrieved_from_provider':False,'new_biological_fits':0,'submitted':False}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 for k in ('archive','transport','output'):p.add_argument('--'+k,type=Path,required=True)
 p.add_argument('--owner-local-bibliography',type=Path);a=p.parse_args();os.umask(0o077)
 assert not a.output.exists()
 q=run(a.archive,a.transport,a.owner_local_bibliography)
 a.output.write_text(json.dumps(q,sort_keys=True,indent=2,allow_nan=False)+'\n');print(json.dumps(q,sort_keys=True))
