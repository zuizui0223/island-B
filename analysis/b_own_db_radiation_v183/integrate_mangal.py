"""Exact native roster and positive recorded visitation, with conservative duplicate audit."""
import argparse,json,pathlib,sys,hashlib,collections,re
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v180'))
from calibrate import readmaster,ident
from parse_sources import points,species,make
COL=['plant_genus','plant_key','visitor_key','guild','study','provider','relation']
K=['island_id','plant_key','visitor_key']
def main(p,o):
 s=p/'v183_sources';receipt=json.loads((s/'receipt.json').read_text())
 f=s/'mangal_island_edges.json';assert hashlib.sha256(f.read_bytes()).hexdigest()==receipt[f.name]['sha256']
 data=json.loads(f.read_text());a={x['network']['id']:x for x in data}
 f=s/'mangal_retry.json'
 if f.exists():
  for x in json.loads(f.read_text()):
   if 'error' not in x:a[x['network']['id']]=x
 n,_=readmaster(p)
 names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda x:ident('plant',x));native=set(names.species)
 old=pd.read_csv(p/'v182_network/local.csv.gz',dtype={'island_id':str},keep_default_na=False)
 glob=pd.read_csv(p/'v182_network/global.csv.gz',keep_default_na=False)
 reg=pd.concat([glob[['visitor_key','guild']],old[['visitor_key','guild']]]).drop_duplicates()
 reg=reg[~reg.guild.isin(['unresolved',''])];reg=reg[~reg.visitor_key.duplicated(keep=False)];reg=reg.set_index('visitor_key').guild.to_dict()
 def name(x):
  t=x.get('taxonomy') or {}
  # Keep only species-verified taxonomy and exact binomial original label.
  # Accepted synonym from Mangal backbone permitted but audited separately.
  z=species(str(x.get('original_name','')));v=species(str(t.get('name','')))
  if t.get('rank')!='species' or not z or not v:return None
  return v
 rows=[];aud=[]
 for i,x in a.items():
  if 'error' in x:continue
  net=x['network'];d=x.get('dataset',{});geo=net.get('geom') or {}
  if geo.get('type')!='Point':continue
  lon,lat=geo['coordinates'];lookup={z['id']:name(z) for z in x['nodes']}
  rec={'network_id':i,'source_study':d.get('name'),'positive_records':len(x['edges']),'classified_exact_plant_visitor_records':0}
  for e in x['edges']:
   # Positive link must explicitly describe floral visitation or pollination.
   if not re.search(r'pollinator|visit|flower',str(e.get('attribute')),re.I):continue
   if e.get('type') not in ['mutualism','unspecified']:continue
   if 'literature' in str(e.get('method','')).lower():continue
   u,v=lookup.get(e['node_from']),lookup.get(e['node_to'])
   if not u or not v:continue
   k=[(plant,visitor) for plant,visitor in [(u,v),(v,u)] if plant in native and ident('visitor',visitor) in reg and visitor not in native]
   if len(k)!=1:continue
   plant,visitor=k[0];g=reg[ident('visitor',visitor)]
   r=make(plant,visitor,g,ident('study','Mangal|'+str(d.get('name'))),ident('provider','Mangal'),'flower')
   rows.append((lat,lon,*r,d.get('name'),i));rec['classified_exact_plant_visitor_records']+=1
  aud.append(rec)
 df=pd.DataFrame(rows,columns=['latitude','longitude']+COL+['public_source_study','network_id']).drop_duplicates()
 z=points(df,str(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'))
 z=z.merge(names,on='plant_key',validate='many_to_one');z=z[z.plant_genus.eq(z.genus)].merge(n,on=['island_id','species','genus'],validate='many_to_one')
 oldset=old[K].drop_duplicates();oldmatch=oldset.merge(n.merge(names,on=['species','genus'])[['island_id','plant_key']],on=['island_id','plant_key']).drop_duplicates()
 z=z.merge(oldset.assign(old=True),on=K,how='left')
 novel=z[z.old.isna()].copy()
 new=novel[['island_id']+COL].drop_duplicates()
 # An additional source claim for an existing link is NOT counted as new evidence.
 U=pd.concat([old,new],ignore_index=True).drop_duplicates()
 dest=p/'v183_network';dest.mkdir(exist_ok=True);U.to_csv(dest/'local.csv.gz',index=False)
 if not (dest/'global.csv.gz').exists():(dest/'global.csv.gz').symlink_to((p/'v182_network/global.csv.gz').resolve())
 z.to_csv(p/'v183_mangal_native_records.csv.gz',index=False)
 src=[]
 for k,q in z.groupby('public_source_study'):
  src.append({'public_source_study':k,'native_links':len(q[K].drop_duplicates()),'previously_absent_links':len(q[q.old.isna()][K].drop_duplicates()),'islands':q.island_id.nunique(),'source_networks':q.network_id.nunique()})
 r={'source_screen':receipt['mangal_screen'],'retried':f.exists(),'retrieval_success':sum('error' not in x for x in a.values()),'exact_island_source_records':len(z),'matched_distinct_links':len(z[K].drop_duplicates()),'matched_islands':z.island_id.nunique(),'matched_studies':z.public_source_study.nunique(),'new_exact_native_links':len(new[K].drop_duplicates()),'new_islands':len(set(new.island_id)-set(old.island_id)),'old_all_claims':len(old),'new_all_claims':len(U),'old_islands':old.island_id.nunique(),'all_islands':U.island_id.nunique(),'source_audit':src,'network_audit':aud}
 (o/'mangal_receipt.json').write_text(json.dumps(r,indent=2,default=lambda x:x.item()))
 print(json.dumps({k:v for k,v in r.items() if k!='network_audit'},indent=2),flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);z=a.parse_args();main(z.private,z.out)
