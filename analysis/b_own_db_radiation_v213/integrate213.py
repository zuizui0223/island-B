"""Exact native island joins of independent published positive floral observations.
Curated bee compilation and restricted European networks are bee-only sensitivity,
not an estimate of all pollinator guilds. Deduplicate across sources at edge level."""
import pathlib,sys,json,hashlib
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v211'))
from integrate211 import expanded,P,registry
from new_sources import j
S=P/'v213_sources';O=P/'v213_owner';O.mkdir(exist_ok=True)
K=['island_id','plant_key','visitor_key']
def baseline():
 n,l,reg=expanded();a=pd.read_csv(P/'v212_owner/extra_named_edges.csv.gz',keep_default_na=False);l=pd.concat([l,a[l.columns]],ignore_index=True).drop_duplicates(K);return n,l,registry(l,reg)
def main():
 n,l,reg=baseline();native=set(n.species)
 a=pd.read_csv(P/'v191_aliases.csv')[['provided','resolved']].dropna().drop_duplicates();alias=a[~a.provided.duplicated(keep=False)].set_index('provided').resolved
 rec={'baseline':{'edges':len(l),'islands':l.island_id.nunique(),'profiles':len(l[['island_id','species']].drop_duplicates())}}
 sources=[]
 def join(q,source):
  r={'candidate_positive':len(q)}
  q['species']=j.names(q.species);q['species']=q.species.where(q.species.isin(native),q.species.map(alias));q['label']=j.names(q.label)
  q=q[q.species.isin(native)&q.label.notna()].copy();r['native_name_positive']=len(q)
  for c in ['latitude','longitude']:q[c]=pd.to_numeric(q[c],errors='coerce')
  q=q[q.latitude.between(-90,90)&q.longitude.between(-180,180)&~(q.latitude.eq(0)&q.longitude.eq(0))]
  pts=q[['latitude','longitude']].drop_duplicates().reset_index(drop=True);pts['point_id']=pts.index
  r['unique_coordinates']=len(pts)
  geo=j.exact_points(pts,P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
  r['island_coordinates']=len(geo)
  q=q.merge(pts,on=['latitude','longitude']).merge(geo,on='point_id').merge(n,on=['island_id','species'],validate='many_to_one')
  q['source']=source;q['visitor_key']=q.label.map(lambda s:j.ident('visitor',s));q['guild']=[j.guild(o,g,f,reg.get(k)) for o,g,f,k in zip(q.order,q.visitor_genus,q.family,q.visitor_key)]
  r['native_positive_rows']=len(q);r['native_islands']=q.island_id.nunique()
  q['plant_key']=q.species.map(lambda s:j.ident('plant',s));q['plant_genus']=q.genus;q['study']=q.survey.map(lambda s:j.ident('reference',s));q['provider']=j.ident('provider',source);q['relation']='flower_visit';q['named']=True
  q=q[q.guild.ne('unresolved')].copy()
  r['classified_rows']=len(q);r['profiles']=len(q[['island_id','species']].drop_duplicates());r['edges']=len(q[K].drop_duplicates());rec[source]=r
  print(source,r,flush=True);return q
 u=pd.read_csv(S/'euppollnet/Interaction_data.csv.gz',encoding='latin1',low_memory=False);m=pd.read_csv(S/'euppollnet/Metadata.csv',encoding='latin1')
 full=m[m.Taxa_recorded.eq('Hymenoptera, Diptera, Lepidoptera and Coleoptera')].Study_id
 rec['euppollnet_raw']={'rows':len(u),'studies':len(m),'full_four_order_studies':len(full)}
 u=u[u.Interaction.gt(0)&u.Plant_rank.eq('SPECIES')&u.Pollinator_rank.eq('SPECIES')&u.Plant_unsure_id.eq('No')&u.Pollinator_unsure_id.eq('No')].copy();u['scope']=np.where(u.Study_id.isin(full),'whole','restricted')
 u['survey']=u.Study_id.astype(str)+':'+u.Network_id.astype(str)
 u=u.rename(columns={'Plant_accepted_name':'species','Pollinator_accepted_name':'label','Pollinator_order':'order','Pollinator_family':'family','Pollinator_genus':'visitor_genus','Latitude':'latitude','Longitude':'longitude'})
 for sc,t in u.groupby('scope'):
  q=join(t,'EuPPollNet_'+sc)
  if sc=='restricted':q=q[q.guild.isin(['bombus','non_bombus_bees'])]
  sources.append((sc,q))
 b=pd.read_csv(S/'curated_bee2026/raw.csv',encoding='latin1',usecols=['interactionTypeName','x','y','coordinated','plant_level','bee_species','bee_genus','bee_family','plant_species','referenceDoi','database','sourceDOI'],low_memory=False)
 rec['curated_raw']={'rows':len(b),'coordinates':int(b.coordinated.sum()),'explicit_visits_or_pollination':int(b.interactionTypeName.isin(['visitsflowersof','pollinates']).sum()),'md5':'a8e280aad62f2f6d99ff00f84ef30cd1'}
 b=b[b.coordinated&b.plant_level.eq('species_level')&b.interactionTypeName.isin(['visitsflowersof','pollinates'])].copy()
 b['survey']='curated:'+b.referenceDoi.fillna(b.sourceDOI).fillna(b.database).fillna('unidentified').astype(str);b['order']='Hymenoptera'
 b=b.rename(columns={'x':'longitude','y':'latitude','bee_species':'label','bee_genus':'visitor_genus','bee_family':'family','plant_species':'species'})
 # taxonomically curated bee compilation: all accepted species are bees.
 q=join(b,'CuratedBee2026');q=q[q.guild.isin(['bombus','non_bombus_bees'])];sources.append(('restricted',q))
 whole=pd.concat([q for sc,q in sources if sc=='whole'],ignore_index=True);bee=pd.concat([q for sc,q in sources if sc=='restricted'],ignore_index=True)
 whole[l.columns].drop_duplicates(K).to_csv(O/'whole_edges.csv.gz',index=False);whole[['island_id','species','label','guild','survey','source','named','genus']].drop_duplicates().to_csv(O/'whole_survey.csv.gz',index=False)
 bee[l.columns].drop_duplicates(K).to_csv(O/'bee_edges.csv.gz',index=False)
 sets=[('whole',whole),('bee',bee)]
 for sc,q in sets:
  q=q.drop_duplicates(K);t=q.merge(l[K],on=K,how='left',indicator=True);add=t[t._merge.eq('left_only')]
  rec[sc]={'edges':len(q),'new_edges_vs_v212':len(add),'islands':q.island_id.nunique(),'new_islands_vs_v212':len(set(q.island_id)-set(l.island_id)),'profiles':len(q[['island_id','species']].drop_duplicates()),'novel_profiles':len(set(map(tuple,q[['island_id','species']].values))-set(map(tuple,l[['island_id','species']].values)))}
 print(rec,flush=True);(O/'receipt.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':main()
