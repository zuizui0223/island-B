"""Observed original networks. Full-community vs bee-only/citizen photo
coverage kept separate. Exact native ledger joins; no co-occurrence inference."""
import pathlib,sys,json,re,zipfile,glob,xml.etree.ElementTree as ET,subprocess, tempfile
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v214'))
from restore214 import P,ident,native
from integrate214 import named
O=P/'v215_owner';O.mkdir(exist_ok=True);S=P/'v215_sources';K=['island_id','plant_key','visitor_key']
def taxguild(o,g,f):
 o=str(o).replace(' ','').lower();f=str(f).replace(' ','').lower();g=str(g)
 if g=='Bombus':return 'bombus'
 if o=='hymenoptera':
  if f in ['apidae','andrenidae','halictidae','megachilidae','colletidae','melittidae','anthophoridae','apida e','anthophoridae']:return 'non_bombus_bees'
  if f=='formicidae':return 'unresolved'
  return 'nonbee_hymenoptera'
 for name in ['diptera','lepidoptera','coleoptera']:
  if name in o:return 'beetle' if name=='coleoptera' else name
 if o in ['aves','passeriformes','apodiformes']:return 'flower_visiting_birds'
 return 'unresolved'
def exact_points(points):
 # GDAL/OGR installed on the owner runner; only exact polygon containment.
 with tempfile.TemporaryDirectory() as d:
  f=pathlib.Path(d)/'p.csv';o=pathlib.Path(d)/'m.csv';points.to_csv(f,index=False)
  s="""from osgeo import ogr
import csv,sys
ds=ogr.Open(sys.argv[1]);ly=ds.GetLayer(0)
with open(sys.argv[2]) as f,open(sys.argv[3],'w') as o:
 r=csv.DictReader(f);w=csv.writer(o);w.writerow(['point_id','island_id'])
 for x in r:
  a,b=float(x['longitude']),float(x['latitude']);pt=ogr.Geometry(ogr.wkbPoint);pt.AddPoint_2D(a,b);ly.SetSpatialFilter(pt);ids=[]
  for y in ly:
   if y.GetGeometryRef().Intersects(pt):ids.append(y.GetField('island_id'))
  if len(set(ids))==1:w.writerow([x['point_id'],ids[0]])
"""
  subprocess.run(['/usr/bin/python3','-c',s,str(P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'),str(f),str(o)],check=True)
  return pd.read_csv(o)
def main():
 n=native(P);l=pd.read_csv(P/'v214_owner/named214.csv.gz',keep_default_na=False);reg=json.loads((P/'v214_owner/registry214.json').read_text());geo=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').set_index('geo_entity');receipts={};allnew=[];restricted=[]
 def join(q,source,scope):
  q=q.copy();q['species']=q.species.astype(str).str.strip().str.replace(r'\s+',' ',regex=True);q['label']=q.label.astype(str).str.strip().str.replace(r'\s+',' ',regex=True)
  raw=len(q);q=q[q.species.map(named)&q.label.map(named)].copy();q=q.merge(n,on=['island_id','species'],validate='many_to_one')
  q['visitor_key']=q.label.map(lambda x:ident('visitor',x));q['plant_key']=q.species.map(lambda x:ident('plant',x));q['plant_genus']=q.genus
  old=q.visitor_key.map(reg);conf=old.notna()&q.guild.ne('unresolved')&q.guild.ne(old);q.loc[conf,'guild']='unresolved';q.loc[old.notna()&~conf,'guild']=old
  q['study']=q.survey.map(lambda x:ident('reference',source+':'+str(x)));q['provider']=ident('provider',source);q['relation']='flower_visit'
  v=q[q.guild.ne('unresolved')][l.columns].drop_duplicates(K)
  a=v.merge(l[K].assign(old=True),on=K,how='left');add=a[a.old.isna()][l.columns]
  receipts[source]={'candidate_positive':raw,'native_positive_named_rows':len(q),'native_profiles':len(q[['island_id','species']].drop_duplicates()),'classified_named_edges':len(v),'new_named_edges':len(add),'islands':q.island_id.nunique(),'scope':scope}
  if scope=='whole':allnew.append(add)
  else:restricted.append(add)
  q.to_csv(O/(source+'_local.csv.gz'),index=False)
 # Teide high-elevation primary field data; only positive visits; explicit herbivore not accepted.
 d=next((S/'teide').glob('*.docx'));z=zipfile.ZipFile(d);root=ET.fromstring(z.read('word/document.xml'));orders={}
 for row in root.findall('.//{*}tbl')[1].findall('./{*}tr'):
  a=[' '.join(x.text or '' for x in c.findall('.//{*}t')).strip() for c in row.findall('./{*}tc')]
  if len(a)==4 and a[3] and a[2] not in ('Order',''):orders[a[3].replace(' ','').lower()]=a[2].replace(' ','')
 # Family spellings in raw source may differ mildly; explicit family mapping from source table only.
 orders['anthophoridae']='Hymenoptera';orders['apidae']='Hymenoptera'
 z=zipfile.ZipFile(next((S/'teide').glob('*.zip')));t=pd.concat([pd.read_csv(z.open(a),sep='\t',encoding='latin1').assign(survey=a) for a in z.namelist()],ignore_index=True)
 t=t[pd.to_numeric(t.flower_visits,errors='coerce').gt(0)&~t.interaction.fillna('').str.contains('herb',case=False)].copy()
 t['label']=t.genus.fillna('')+' '+t.species.fillna('');t['guild']=[taxguild(orders.get(str(f).replace(' ','').lower(),''),g,f) for f,g in zip(t.family,t.genus)]
 t['island_id']=geo.loc['Tenerife','island_id'];t['species']=t.plant
 join(t[['island_id','species','label','guild','survey']],'teide','whole')
 # Bonaire bee-only original floral-host foraging records, independent source scope.
 t=pd.read_csv(next((S/'bonaire_bees').glob('*.csv')),sep='\t',low_memory=False);t=t[t.island.eq('Bonaire')&t.behavior.eq('foraging')].copy()
 t['species']=t.associatedTaxa.str.extract(r'^floral host:"([^"]+)"$')[0];t['label']=t.genus.fillna('')+' '+t.specificEpithet.fillna('');t['guild']='non_bombus_bees';t['island_id']=geo.loc['Bonaire','island_id'];t['survey']='Bonaire_BEE'
 join(t.dropna(subset=['species'])[['island_id','species','label','guild','survey']],'bonaire','bee_only')
 # Citizen photo records with expert validation + exact island coordinates;
 # lack of a full-community survey prevents use in the primary FD denominator.
 t=pd.read_excel(next((S/'life4pollinators').glob('*.xlsx')));t=t[t['Photo.included/Not.included/Not.identified'].eq('Included')&t['Photo.validation'].eq('certified')].copy()
 t=t.rename(columns={'Plant.taxon.given.by.taxonomist':'species','Pollinator.taxon.given.by.taxonomist':'label','Latitude':'latitude','Longitude':'longitude'})
 for c in ['latitude','longitude']:t[c]=pd.to_numeric(t[c],errors='coerce')
 t=t[t.latitude.between(-90,90)&t.longitude.between(-180,180)]
 pts=t[['latitude','longitude']].drop_duplicates().reset_index(drop=True);pts['point_id']=pts.index
 t=t.merge(pts,on=['latitude','longitude']).merge(exact_points(pts),on='point_id')
 t['guild']=[taxguild(o,g,f) for o,g,f in zip(t['Pollinator.order.given.by.taxonomist'],t['Pollinator.genus.given.by.taxonomist'],t['Pollinator.family.given.by.taxonomist'])]
 t['survey']='LIFE4Pollinators_photo'
 join(t[['island_id','species','label','guild','survey']],'life4pollinators','photo_presence')
 # Optional full DoPI scan integrated separately by a follow-on audited parser.
 if (O/'dopi_whole_candidates.csv.gz').exists():
  join(pd.read_csv(O/'dopi_whole_candidates.csv.gz'),'dopi20_whole','whole')
 if (O/'dopi_restricted_candidates.csv.gz').exists():
  join(pd.read_csv(O/'dopi_restricted_candidates.csv.gz'),'dopi20_restricted','restricted_visits')
 a=pd.concat(allnew,ignore_index=True).drop_duplicates(K);a.to_csv(O/'new_named215.csv.gz',index=False)
 b=pd.concat(restricted,ignore_index=True).drop_duplicates(K);b.to_csv(O/'restricted215.csv.gz',index=False)
 receipts['total']={'whole_new_named':len(a),'restricted_new_named':len(b),'whole_new_profiles':len(set(zip(a.island_id,a.species))-set(zip(l.island_id,l.species))),'whole_total':len(l)+len(a),'original_scope':'Terceira archive byte-identical to v212, excluded as duplicate'}
 (O/'integration215.json').write_text(json.dumps(receipts,indent=2));print(json.dumps(receipts,indent=2),flush=True)
if __name__=='__main__':main()
