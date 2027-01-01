"""Target public alternative flower-specific observation fields, not generic hosts.
No owner roster in Actions. Research-grade open exact records only; output sealed.
Source-field names documented in iNaturalist public posts 96777/75887/72893.
"""
import pathlib,sys,io,zipfile,hashlib,json
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v192'))
import inat_source as v
v.FIELDS={'Visiting a flower of: (Interaction)':'visit','Nectar / Pollen delivering plant':'visit','Nectar Plant':'visit'}
v.BOXES={k:v.BOXES[k] for k in ['Hawaii','Galapagos','Canary_Madeira','Azores','Mascarenes','Seychelles','Cape_Verde','Ogasawara','Caribbean','Society_Marquesas','Fiji','Samoa_Tonga']}
# Separate explicitly flower-visiting and nectar-plant annotations. Preserve
# source field in the receipt and record; duplicate observation IDs kept once.
o=pathlib.Path('source-out');o.mkdir(exist_ok=True)
c=v.APIClient(360)
allrows=set();rq=[];rs={};ds=[]
for field,direction in list(v.FIELDS.items()):
 v.FIELDS={field:direction}
 rows,queries=v.acquire(c,'archipelagos')
 rq.extend(queries)
 rows=set(rows)-allrows
 allrows.update(rows)
 c.budget=550
 d,stats,errs,n,res=v.resolve(c,rows);d['source_field']=field;ds.append(d)
 rs[field]=dict(annotations=len(rows),counts=stats,taxon_errors=errs,taxon_ids=n,resolved_ids=res)
d=v.pd.concat(ds,ignore_index=True).drop_duplicates(['study','plant_key','visitor_key','latitude','longitude'])
r=dict(scope='alternative_fields_oceanic',source='https://api.inaturalist.org/v1/observations',fields=list(rs),queries=rq,field_receipts=rs,distinct_annotations=len(allrows),output_rows=len(d),requests=c.n,complete_scope=all(q['complete'] for q in rq) and len(rq)==3*len(v.BOXES) and not any(t['taxon_errors'] for t in rs.values()),own_db_read=False,community_annotation=True,verified_pollination_effectiveness=False)
buf=io.BytesIO()
with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:z.writestr('claims.csv',d.to_csv(index=False))
b=v.encrypt(buf.getvalue(),v.serialization.load_pem_public_key((R/'b_own_db_radiation_v192/source_recipient_public.pem').read_bytes()))
(o/'source.sealed').write_bytes(b);r['sealed_sha256']=hashlib.sha256(b).hexdigest();(o/'receipt.json').write_text(json.dumps(r,indent=2))
print('SOURCE_SUMMARY', {k:v for k,v in r.items() if k!='queries'},flush=True)
