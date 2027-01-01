"""Exact native plant-island joins for new field annotation claims; source fields
retained, same observation/partner never counted twice. Restricted field studies
are separate sensitivity, never a whole-community estimate."""
import pathlib,sys,json,gzip,zipfile,hashlib,io
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v208'))
import species_pairs208 as v
from new_sources import j
from cryptography.hazmat.primitives import serialization
from seal import decrypt
P=v.P;O=P/'v210_owner';O.mkdir(exist_ok=True)
K=['island_id','plant_key','visitor_key']
def integrate():
 n,l,reg=v.load()
 with zipfile.ZipFile(P/'v210_inat.zip') as z:
  r=json.loads(z.read('receipt.json'));b=z.read('source.sealed');assert hashlib.sha256(b).hexdigest()==r['sealed_sha256']
 with zipfile.ZipFile(io.BytesIO(decrypt(b,serialization.load_pem_private_key((P/'key.pem').read_bytes(),None)))) as z:q=pd.read_csv(z.open('claims.csv'),keep_default_na=False)
 assert len(q)==r['output_rows']
 # exact point-in-polygon, not island assigned by plant range
 x=q[['latitude','longitude']].drop_duplicates().reset_index(drop=True);x['point_id']=x.index
 a=j.exact_points(x,P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
 q=q.merge(x,on=['latitude','longitude'],validate='many_to_one').merge(a,on='point_id',validate='many_to_one')
 names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda x:x.species.map(lambda v:j.ident('plant',v)))
 d=q.merge(names,on='plant_key',validate='many_to_one');d=d[d.plant_genus.eq(d.genus)]
 # Only unambiguous accepted synonym and source genus; no genus-only matches.
 aa=pd.read_csv(P/'v191_aliases.csv')[['provided','resolved']].dropna().drop_duplicates();aa=aa[~aa.provided.duplicated(keep=False)]
 aa=aa[aa.resolved.isin(n.species)].copy();aa['plant_key']=aa.provided.map(lambda s:j.ident('plant',s));aa['alias_genus']=aa.provided.str.split().str[0]
 u=q.merge(aa,on='plant_key',validate='many_to_one');u=u[u.plant_genus.eq(u.alias_genus)].rename(columns={'resolved':'species'});u['genus']=u.species.str.split().str[0];u['plant_genus']=u.genus;u['plant_key']=u.species.map(lambda s:j.ident('plant',s))
 z=pd.concat([d,u],ignore_index=True).merge(n,on=['island_id','species','genus'],validate='many_to_one')
 # Accept classified source taxonomy if old registry is unknown; reject conflicts.
 old=z.visitor_key.map(reg);bad=old.notna()&z.guild.ne('unresolved')&z.guild.ne(old);z.loc[bad,'guild']='unresolved';z.loc[~bad&z.guild.eq('unresolved')&old.notna(),'guild']=old
 z=z.merge(l[K].drop_duplicates().assign(existing=True),on=K,how='left')
 z['new']=z.existing.isna()
 o=pd.read_csv(P/'v207_owner/origin_crosswalk.csv').set_index('island_id')
 st=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
 st=st[st.origin_status.eq('native')][['island_id','species','endemic_status']].drop_duplicates()
 z=z.merge(st,on=['island_id','species'],validate='many_to_one');z['arch']=z.island_id.map(o.archipelago)
 # All three fields explicitly refer to floral visitation or nectar/pollen
 # resources; latter annotations are sensitivity vs direct field, not proof of contact.
 frag=z[z.new].drop_duplicates(K).copy()
 frag[l.columns].to_csv(O/'annotation_new_edges.csv.gz',index=False)
 # Source-specific labels preserved for tier comparison in derived checkpoint.
 z[['island_id','species','visitor_key','source_field','guild','new','arch','endemic_status']].drop_duplicates().to_csv(O/'annotation_native_claims.csv.gz',index=False)
 # Positive observations in original publication only, named island and native roster.
 # Aslan 2014 doi:10.1111/cobi.12193 p.5: legitimate C. parviflora visits
 # by both listed bird species. For C. montis-loa only Z. japonicus
 # unambiguously legitimate; include other visitors in visitation-only sensitivity.
 # Cyanea stictophylla outplanted, exclude; C. hawaiiensis all visits illegitimate.
 pubs=[('Hawai\'i Island','Clermontia parviflora','Zosterops japonicus','flower_visiting_birds','Aslan2014','legitimate'),
       ('Hawai\'i Island','Clermontia parviflora','Himatione sanguinea','flower_visiting_birds','Aslan2014','legitimate'),
       ('Hawai\'i Island','Clermontia montis-loa','Zosterops japonicus','flower_visiting_birds','Aslan2014','legitimate'),
       ('Hawai\'i Island','Clermontia montis-loa','Chlorodrepanis virens','flower_visiting_birds','Aslan2014','visit_only'),
       ('Hawai\'i Island','Clermontia montis-loa','Drepanis coccinea','flower_visiting_birds','Aslan2014','visit_only'),
       ('Hawai\'i Island','Clermontia hawaiiensis','Zosterops japonicus','flower_visiting_birds','Aslan2014','visit_only'),
       ('Hawai\'i Island','Clermontia hawaiiensis','Chlorodrepanis virens','flower_visiting_birds','Aslan2014','visit_only'),
       ('El Hierro','Echium hierrense','Gallotia caesaris','flower_visiting_reptiles','HerpetolRev2011','legitimate'),
       ('Maui Island','Dubautia menziesii','Apis mellifera','non_bombus_bees','Flora2025','visit_only')]
 f=pd.DataFrame(pubs,columns=['location','species','visitor','guild','survey','mode'])
 loc=o.reset_index();loc=loc[~loc.geo_entity.duplicated(keep=False)].set_index('geo_entity').island_id.to_dict();f['island_id']=f.location.map(loc)
 f['plant_key']=f.species.map(lambda s:j.ident('plant',s));f['visitor_key']=f.visitor.map(lambda s:j.ident('visitor',s));f=f.merge(n,on=['island_id','species'],validate='many_to_one')
 f['plant_genus']=f.genus;f['study']=f.survey.map(lambda s:j.ident('reference',s));f['provider']=f.survey.map(lambda s:j.ident('provider',s));f['relation']='flower_visit'
 f=f.merge(l[K].drop_duplicates().assign(existing=True),on=K,how='left');f['new']=f.existing.isna();f.to_csv(O/'field_named.csv.gz',index=False)
 rec=dict(source_rows=r['output_rows'],exact_polygon_claims=len(q),native_claims=len(z),native_unique_links=len(z[K].drop_duplicates()),new_named_links=len(frag),classified_new_links=int(frag.guild.ne('unresolved').sum()),new_plant_island_profiles=len(frag[['island_id','species']].drop_duplicates()),endemic_new_plant_island_profiles=len(frag[frag.endemic_status.eq('endemic')][['island_id','species']].drop_duplicates()),new_islands=frag.island_id.nunique(),primary_existing_edges=len(l),conflicts=int(bad.sum()),fields={k:{'new_links':len(a[K].drop_duplicates()),'native_links':len(z[z.source_field.eq(k)][K].drop_duplicates())} for k,a in frag.groupby('source_field')},archipelagos={str(k):{'new_links':len(a),'plants':a.species.nunique(),'endemic_profiles':len(a[a.endemic_status.eq('endemic')][['species','island_id']].drop_duplicates())} for k,a in frag.groupby('arch',dropna=False)},field_named_native=len(f),field_named_novel=int(f.new.sum()),field_named_legit_novel=int((f.new&f['mode'].eq('legitimate')).sum()))
 (O/'integration_receipt.json').write_text(json.dumps(rec,indent=2));print(rec,flush=True)
if __name__=='__main__':integrate()
