#!/usr/bin/env python3
"""Owner-local corroboration using independently published A-Islands v1.0.
Only anonymous aggregate leaves custody. No old source identity or new status adoption.
"""
import argparse,collections,hashlib,io,json,os,re,tempfile,zipfile
from pathlib import Path,PurePosixPath
import pandas as pd
import geopandas as gpd
ARCHIVE='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
PUBLIC='043edabc43682b5bd149a50b324c634473774dc49a73430ac7cd90f99568907b'
GEO='b60c9c746f6f0b20758193e0fbe067958ab6309dc6ab1fae56b80c29e2be80b3'
INPUTS={'fixed/source/current/evidence/direct_only_trait_ledger.csv.gz':'9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745','fixed/canonical/input/chapter1_status_flora.csv.gz':'6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a','fixed/isolation/results/purpose_shortest_island_data.csv':'9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a','fixed/source/result/island_source_assignments.csv.gz':'8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44','fixed/source/source/gift_native_mainland_flora.csv.gz':'3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef'}
T=['flower_primary_color','floral_form','floral_symmetry']; K=['island_id','accepted_species']
SRC='GIFT_origin+WCVP_endemism'
EXPECTED_PUBLIC_RECORD='20eb077d85f752a73f98436065eedd1319daa4f698dc07d95323cf49cae40545'
EXPECTED_GEO_GPKG='623f872bb16c2090fabd3f7ce98fa7f2581c652bc20f1bea089a1c36ae6bcc2a'
def sha(b):return hashlib.sha256(b).hexdigest()
def dig(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def unpack(path,root):
 with zipfile.ZipFile(path) as z:
  assert z.testzip() is None and len(z.namelist())==len(set(z.namelist()))
  assert all(not PurePosixPath(n).is_absolute() and '..' not in PurePosixPath(n).parts for n in z.namelist())
  z.extractall(root)
def vc(s):return {str(k):int(v) for k,v in s.value_counts().items()}
def classify(r):
 # Use only explicitly indicated local origin fields, NOT national status_APC.
 if r.native not in ('0','1','NA','') or r.naturalized not in ('0','1','NA',''):return 'invalid_field'
 n=r.native_indicated=='1' and r.native=='1';i=r.naturalized_indicated=='1' and r.naturalized=='1'
 if n and i:return 'row_conflict'
 if n:return 'native'
 if i:return 'introduced'
 return 'unresolved'
def resolve_states(s):
 v=set(s)
 if 'row_conflict' in v or {'native','introduced'}<=v:return 'conflict'
 if 'native' in v:return 'native'
 if 'introduced' in v:return 'introduced'
 return 'unresolved'
def fixture():
 from types import SimpleNamespace as S
 assert classify(S(native='0',naturalized='NA',native_indicated='1',naturalized_indicated='0'))=='unresolved'
 assert classify(S(native='1',naturalized='1',native_indicated='1',naturalized_indicated='1'))=='row_conflict'
 assert classify(S(native='1',naturalized='0',native_indicated='0',naturalized_indicated='1'))=='unresolved'
 assert resolve_states(['native','introduced'])=='conflict' and resolve_states(['native','row_conflict'])=='conflict'
 assert resolve_states(['native','unresolved'])=='native'
def spatial(a,g):
 # Historical GIFT cutoffs (both overlaps >= .70, IoU >= .50, margin >= .20).
 # Additional reverse uniqueness: reject two provider islands sharing a target.
 a=a.to_crs(6933).copy();g=g.to_crs(6933).copy()
 a.geometry=a.geometry.make_valid();g.geometry=g.geometry.make_valid();si=g.sindex
 out=[]
 for r in a.itertuples():
  geom=r.geometry;c=[]
  if geom.area>0:
   for j in si.query(geom,predicate='intersects'):
    h=g.iloc[int(j)];b=h.geometry;v=geom.intersection(b).area
    if v>0 and b.area>0:c.append((v/(geom.area+b.area-v),min(v/geom.area,v/b.area),str(h.island_id)))
  c.sort(reverse=True)
  if not c:out.append((r.island_ID,'','no_intersection',0.,0.));continue
  iou,overlap,key=c[0];amb=len(c)>1 and iou-c[1][0]<.20
  status='ambiguous' if amb else 'accepted' if iou>=.50 and overlap>=.70 else 'insufficient_overlap'
  out.append((r.island_ID,key,status,iou,overlap))
 m=pd.DataFrame(out,columns=['island_ID','island_id','spatial_status','iou','overlap']);d=m[m.spatial_status.eq('accepted')];dup=set(d.loc[d.island_id.duplicated(False),'island_id']);m.loc[m.spatial_status.eq('accepted')&m.island_id.isin(dup),'spatial_status']='reverse_ambiguous'
 return m

def run(archive,public,geometry,queue=None):
 fixture();assert (dig(archive),dig(public),dig(geometry))==(ARCHIVE,PUBLIC,GEO)
 with zipfile.ZipFile(archive) as z:
  assert z.testzip() is None and all(sha(z.read(p))==h for p,h in INPUTS.items())
  def read(i):
   p=list(INPUTS)[i];return pd.read_csv(z.open(p),compression='gzip' if p.endswith('.gz') else None,dtype=str,keep_default_na=False)
  t,f,geo=read(0),read(1),read(2)
 t=t[t.trait_name.isin(T)&t.evidence_scope.eq('species_direct')&t.evidence_quality.isin(['high','medium'])&t.normalized_value.ne('')&~t.normalized_value.str.contains('|',regex=False)]
 assert not t.duplicated(['accepted_species','trait_name']).any()
 ref=t.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=T);assert len(ref)==2234
 f=f[f.accepted_species.isin(ref.index)];assert not f.duplicated(K).any();n=f.groupby('island_id').size();f=f[f.island_id.isin(n[n>=30].index)].copy()
 assert len(f)==81635 and f.island_id.nunique()==928 and vc(f.origin_status)=={'unresolved':71745,'native':7536,'introduced':2354}
 geo=geo.assign(lat=pd.to_numeric(geo.island_latitude),lon=pd.to_numeric(geo.island_longitude),frozen_area=pd.to_numeric(geo.area_km2));f=f.merge(geo[['island_id','analysis_regime']],on='island_id',validate='many_to_one')
 with tempfile.TemporaryDirectory(prefix='b-a-islands-') as tmp:
  p=Path(tmp)/'data';p.mkdir();q=Path(tmp)/'geo';q.mkdir();unpack(public,p);unpack(geometry,q)
  m=json.loads((p/'intake_receipt.json').read_bytes());assert m['doi']=='10.5281/zenodo.10775810' and m['version']=='Version 1.0' and m['license']=='cc-by-4.0' and not m['focal_keys_sent'] and not m['private_source_opened']
  assert sha((p/'record.json').read_bytes())==m['record_sha256']==EXPECTED_PUBLIC_RECORD
  assert set(x.name for x in p.iterdir())=={x['name'] for x in m['files']}|{'record.json','intake_receipt.json'}
  for x in m['files']:
   b=(p/x['name']).read_bytes();alg,h=x['provider_checksum'].split(':',1);assert hashlib.new(alg,b).hexdigest()==h and sha(b)==x['sha256'] and len(b)==x['bytes']
  receipt=json.loads((q/'receipt.json').read_bytes());assert receipt['global_islands']==8265 and receipt['public_geometry_rows']==437 and not receipt['focal_private_keys_used'] and receipt['historical_code_commit']=='4f298029ce83a1a8c8573f7db48d3a54878aa0d6'
  assert dig(q/'gshhg_australia.gpkg')==receipt['sha256']==EXPECTED_GEO_GPKG
  g=gpd.read_file(q/'gshhg_australia.gpkg');a=gpd.read_file(p/'A-Island_shape.shp');a['island_ID']=a.island_ID.astype(int).astype(str)
  s=pd.read_csv(p/'species_data.csv',dtype=str,keep_default_na=False);l=pd.read_csv(p/'island_data.csv',dtype=str,keep_default_na=False)
  # Reference file contains non-UTF8 characters; preserve the original bytes above.
  b=pd.read_csv(p/'reference_data.csv',encoding='cp1252',dtype=str,keep_default_na=False)
 assert len(s)==59773 and len(l)==1349 and len(b)==134 and len(a)==887 and len(g)==437
 assert l.list_ID.is_unique and b.ref_ID.is_unique and b.full_ref.str.strip().ne('').all() and a.island_ID.is_unique and g.island_id.is_unique and l.island_ID.nunique()==843
 assert set(l.island_ID)<=set(a.island_ID) and set(s.list_ID)<=set(l.list_ID) and set(l.ref_ID)<=set(b.ref_ID)
 z=geo.merge(g[['island_id','area_km2']],on='island_id',suffixes=('_old','_new'),validate='one_to_one');assert len(z)==437
 max_area=float(((z.frozen_area-z.area_km2_new)/z.frozen_area).abs().max());assert max_area<1e-10
 bbox=set(geo.loc[geo.lat.between(-44,-9)&geo.lon.between(112,155)&geo.island_id.isin(f.island_id),'island_id']);assert len(bbox)==20 and bbox<=set(g.island_id)
 match=spatial(a[a.island_ID.isin(l.island_ID)],g);assert len(match)==843
 valid=match[match.spatial_status.eq('accepted')];assert not valid.island_id.duplicated().any()
 matched=valid[valid.island_id.isin(f.island_id)].copy();targets=set(matched.island_id);subset=f[f.island_id.isin(targets)]
 assert len(targets)==len(matched)
 # Exact taxon on standardized name; raw-name exact binomial is primary tier.
 joined=s.merge(l,on='list_ID',validate='many_to_one').merge(b,on='ref_ID',validate='many_to_one').merge(matched,on='island_ID',validate='many_to_one')
 joined['accepted_species']=joined.species_update.str.strip();joined=joined.merge(f[K+['origin_status','status_source','analysis_regime']],on=K,validate='many_to_one')
 joined['candidate']=joined.apply(classify,axis=1)
 joined['strict_name']=joined.species_orig.str.strip().eq(joined.accepted_species)&joined.accepted_species.str.fullmatch(r'[A-Z][a-z-]+ [a-z][a-z-]+')
 def assess(rows):
  y=rows.groupby(K,sort=True).agg(provider_state=('candidate',resolve_states),source_rows=('list_ID','size'),lists=('list_ID','nunique'),refs=('ref_ID','nunique')).reset_index().merge(f[K+['origin_status','status_source','analysis_regime']],on=K,validate='one_to_one')
  y['old_source']=y.status_source.ne('');y['old_origin']=y.origin_status
  def summarize(v):
   ct=pd.crosstab(v.old_origin,v.provider_state);explicit=v.provider_state.isin(['native','introduced']);known=v.old_origin.ne('unresolved');new=explicit&~known
   return {'matched_pairs':len(v),'matched_islands':int(v.island_id.nunique()),'explicit_nonconflicting_pairs':int(explicit.sum()),'provider_state_counts':vc(v.provider_state),'old_by_provider':{str(k):{str(c):int(n) for c,n in rr.items()} for k,rr in ct.to_dict(orient='index').items()},'known_agreement':int((explicit&known&v.old_origin.eq(v.provider_state)).sum()),'known_disagreement':int((explicit&known&~v.old_origin.eq(v.provider_state)).sum()),'new_candidate_pairs':int(new.sum()),'new_native_candidates':int((new&v.provider_state.eq('native')).sum()),'new_introduced_candidates':int((new&v.provider_state.eq('introduced')).sum()),'new_candidates_with_old_unresolved_source':int((new&v.old_source).sum()),'new_candidates_without_old_source':int((new&~v.old_source).sum()),'new_candidate_islands':int(v.loc[new,'island_id'].nunique())}
  return y,{'rows':len(rows),'lists':int(rows.list_ID.nunique()),'references':int(rows.ref_ID.nunique()),'source_row_state_counts':vc(rows.candidate),'all':summarize(y),'by_region':{k:summarize(v) for k,v in y.groupby('analysis_regime')}}
 broad,br=assess(joined);strict,st=assess(joined[joined.strict_name]);assert len(strict)<=len(broad)
 # A conflicting updated-name-only row is a warning even where strict tier agrees.
 ss=strict.merge(broad[K+['provider_state']],on=K,suffixes=('_strict','_updated'),validate='one_to_one');warn=ss.provider_state_strict.isin(['native','introduced'])&ss.provider_state_updated.eq('conflict')
 # Explicit source rows for private review, with actual original bibliography.
 if queue:
  columns=K+['analysis_regime','origin_status','status_source','species_orig','species_update','list_ID','ref_ID','survey_year_last','native_indicated','naturalized_indicated','native','naturalized','candidate','strict_name','full_ref','iou','overlap']
  with queue.open('x',encoding='utf-8',newline='') as h:joined[columns].sort_values(K+['list_ID','ref_ID']).to_csv(h,index=False)
 return {'status':'new_published_source_corroboration_not_historical_recovery','source_run':48493742614,'source_data_artifact':16375299731,'source_geometry_artifact':16375647655,'archive_sha256':ARCHIVE,'provider_zip_sha256':PUBLIC,'geometry_zip_sha256':GEO,'all_five_frozen_input_hashes_verified':True,'public_source':m,'public_geometry_receipt':receipt,'reconstructed_geo_ids_match_frozen':len(z),'max_relative_geo_area_error':max_area,'coarse_australian_bbox_focal_islands':len(bbox),'provider_list_islands':843,'provider_polygons':887,'provider_spatial_status_counts':vc(match.spatial_status),'focal_matched_islands':len(targets),'focal_pairs_on_matched_islands':len(subset),'frozen_origin_counts_on_matched_islands':vc(subset.origin_status),'matched_geometry_min_bidirectional_overlap':float(matched.overlap.min()) if len(matched) else None,'matched_geometry_min_iou':float(matched.iou.min()) if len(matched) else None,'updated_name_exact_tier':br,'raw_and_updated_binomial_exact_tier':st,'strict_explicit_with_expanded_tier_conflict':int(warn.sum()),'private_review_rows':len(joined) if queue else 0,'private_review_sha256':dig(queue) if queue else None,'original_selected_origin_sources_recovered':0,'new_origin_labels_adopted':0,'new_biological_fits':0,'native_support_gate_retested':False,'historical_source_independence_established':False,'protected_focal_keys_exported_to_git':False,'rights_for_frozen_inputs_cleared':False,'reviewer_access_approved':False}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 for n in ('archive','public','geometry','output'):p.add_argument('--'+n,type=Path,required=True)
 p.add_argument('--owner-local-queue',type=Path);p.add_argument('--authorized-local-inputs',action='store_true');a=p.parse_args();os.umask(0o077)
 assert a.authorized_local_inputs and os.environ.get('GITHUB_ACTIONS','').lower()!='true' and not a.output.exists()
 v=run(a.archive,a.public,a.geometry,a.owner_local_queue)
 with a.output.open('x') as f:json.dump(v,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
 print(json.dumps({k:v[k] for k in ('provider_spatial_status_counts','focal_matched_islands','focal_pairs_on_matched_islands','frozen_origin_counts_on_matched_islands','updated_name_exact_tier','raw_and_updated_binomial_exact_tier','strict_explicit_with_expanded_tier_conflict')},indent=2))
