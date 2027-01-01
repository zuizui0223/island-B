"""Recover exact source-locality links, preserving v199 native-owner identity."""
import sys,pathlib,json,zipfile
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v200'))
import visitors as v
j=v.j;P=j.P;O=P/'v201_owner';O.mkdir(exist_ok=True);S=P/'v201_sources';K=v.EK
# Unique plant and visitor counts from Table 1, Traveset et al 2013
# doi:10.1098/rspb.2012.3040. Dore rows differ by at most one link.
GAL={412:(3657927,18,60,125),413:(3653096,21,76,133),414:(3651510,24,69,168),415:(3651445,23,76,215),416:(3651946,21,93,234)}
SYN={'florencei':'societatis','grayanus':'grayanum','huahineense':'huahineense','manono':'manono','nadeaudii':'nadeaudii','orohenense':'orohenense','papenooense':'papenooense','st-johnii':'myrtifolium','taitensis':'taitense','temehaniensis':'temehaniense'}
H={'Huahine':4034374,'Moorea':4034185,'Tahiti':4033649,'Amami':1865354,'Okinawa':1854346,'Ishigaki':1861417,'Iriomote':1861484}
MOTH={2:'anthophilia',3:'perplexa',4:'corruptrix',5:'lanceolatella',6:'bipollenella'}
def main():
 n,l,reg=v.load('primary')
 g=pd.read_csv(zipfile.ZipFile(P/'recovered_191/v191_gazetteer.zip').open('island_names.csv.gz'),compression='gzip',low_memory=False)
 ids=set(t[0] for t in GAL.values())|set(H.values())|{3373059,3372530,934815,2192678,2193912,2191329,4033015}
 x=g[g.geoname_id.isin(ids)][['geoname_id','latitude','longitude']].drop_duplicates().rename(columns={'geoname_id':'point_id'})
 assert not x.point_id.duplicated().any()
 il=j.exact_points(x,P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg').set_index('point_id').island_id.to_dict()
 native=set(n.species);alias=pd.read_csv(P/'v191_aliases.csv').dropna(subset=['provided','resolved'])[['provided','resolved']].drop_duplicates();alias=alias[~alias.provided.duplicated(keep=False)].set_index('provided').resolved.to_dict()
 def accept(x):
  x=j.names(x);z=x.map(alias);return x.where(x.isin(native),z.where(z.isin(native)))
 d=pd.read_csv(P/'v198_sources/dore/network interaction data.txt',sep='\t',encoding='latin1',low_memory=False)
 z=pd.read_csv(P/'v199_sources/thebault/network interaction data.txt',sep='\t',encoding='latin1',low_memory=False)
 ty=z.assign(visitor=j.names(z.pollinatorgenus+' '+z.pollinatorspecies))[['visitor','pollinatorfamily','pollinatororder']].dropna().drop_duplicates();ty=ty[~ty.visitor.duplicated(keep=False)].set_index('visitor')
 def make(a,source):
  a=a.copy();a['species']=accept(a.species);a['visitor']=j.names(a.visitor);a=a.dropna(subset=['island_id','species','visitor']).merge(n,on=['island_id','species'],validate='many_to_one')
  a['plant_key']=a.species.map(lambda x:j.ident('plant',x));a['visitor_key']=a.visitor.map(lambda x:j.ident('visitor',x))
  a['guild']=[j.guild(o,vis.split()[0],f,reg.get(k)) for o,vis,f,k in zip(a.order,a.visitor,a.family,a.visitor_key)]
  a['plant_genus']=a.genus;a['study']=a.ref.map(lambda x:j.ident('reference',str(x)));a['provider']=j.ident('provider',source);a['relation']='flower'
  return a[l.columns].drop_duplicates()
 def dore(mapping,ref):
  a=d[d.id_network.isin(mapping)].copy();a['island_id']=a.id_network.map(mapping).map(il)
  a['species']=j.names(a.plantgenus+' '+a.plantspecies);a['visitor']=j.names(a.pollinatorgenus+' '+a.pollinatorspecies);a['family']=a.visitor.map(ty.pollinatorfamily).fillna('');a['order']=a.pollinatororder;a['ref']=ref
  return make(a,ref)
 receipt={'base_primary':len(l),'sources':{},'galapagos_crosswalk':[]}
 for k,(gid,p,a,i) in GAL.items():
  q=d[d.id_network.eq(k)];p0=len(q[['plantgenus','plantspecies']].drop_duplicates());a0=len(q[['pollinatorgenus','pollinatorspecies']].drop_duplicates())
  assert (p0,a0)==(p,a) and abs(len(q)-i)<=1
  receipt['galapagos_crosswalk'].append(dict(network=k,geoname_id=gid,plants=p,animals=a,source_links=i,compiled_rows=len(q),island_in_polygons=gid in il))
 add={'Galapagos2013':dore({k:v[0] for k,v in GAL.items()},'10.1098/rspb.2012.3040'),
      'Flores2002':dore({20:3373059,19:934815},'10.1046/j.1472-4642.2002.00148.x')}
 # Named-island bird data already audited in v200 (54 novel to v199).
 a=pd.read_csv(P/'v200_owner/bird_native_new_edges.csv.gz',dtype={'island_id':str});a['family']='Trochilidae';a['order']='Aves';a['ref']='Dalsgaard2021_network_'+a.network_id.astype(str);add['Hummingbird2021']=make(a[['island_id','species','visitor','family','order','ref']],'Dalsgaard2021')
 # Source explicitly gives species/clade identity; unassigned Pacific clades
 # are not inserted as fictitious species into global guild networks.
 rows=[]
 for name,gid in H.items():
  file=S/'brood_pollination'/f'Hembry_et_al_{name}_quantitative.xlsx'
  if not file.exists():continue
  mat=pd.read_excel(file,index_col=0);pac=name in ['Huahine','Moorea','Tahiti']
  for sp,s in mat.iterrows():
   sp=str(sp).replace('‐','-').strip();candidates=['Phyllanthus '+sp,'Glochidion '+SYN.get(sp,sp)] if pac else ['Glochidion '+sp,'Phyllanthus '+sp]
   # Source-author listed exact Pacific synonym; for JP only owner-resolved names.
   matched=set()
   for a0 in candidates:
    for a1 in [a0,alias.get(a0)]:
     if a1 is not None and ((n.island_id.eq(il.get(gid)))&n.species.eq(a1)).any():matched.add(a1)
   resolved=next(iter(matched)) if len(matched)==1 else None
   for cl,num in s.items():
    if not pd.notna(num) or not isinstance(num,(int,float,np.integer,np.floating)) or num<=0:continue
    if pac:
     visitor='Epicephala_clade_'+str(cl).strip().lower().replace('clade','').replace('_','').replace(' ','')
    else:
     visitor='Epicephala '+MOTH[int(cl)] if str(cl).isdigit() and int(cl) in MOTH else None
    rows.append((name,il.get(gid),sp,resolved,visitor,pac,int(num)))
 brood=pd.DataFrame(rows,columns=['island','island_id','source_epithet','species','visitor','clade_only','n'])
 brood.to_csv(O/'brood_source.csv.gz',index=False)
 receipt['brood_raw']={'islands':brood.island.nunique(),'positive_cells':len(brood),'individuals':int(brood.n.sum()),'owner_matched_cells':int(brood.species.notna().sum()),'owner_matched_plant_islands':len(brood.dropna(subset=['species'])[['island','species']].drop_duplicates()),'clade_only_cells':int(brood.clade_only.sum())}
 a=brood[~brood.clade_only&brood.species.notna()].copy();a['family']='Gracillariidae';a['order']='Lepidoptera';a['ref']='Hembry2018_brood_collection'
 # Rearing evidence is biologically targeted, retain separate sensitivity not primary.
 add['Brood_named_sensitivity']=make(a,'Hembry2018')
 # Explicit named-island museum labels only; no Snares archipelago-to-island imputation.
 f=S/'nz_museum'/'CMNZ_Insect_flower_interaction_dataset v0.2.tsv'
 if f.exists():
  a=pd.read_csv(f,sep='\t',low_memory=False)
  def loc(s):
   if not isinstance(s,str):return None
   for w,gid in [('Antipodes Island',2193912),('Campbell Island',2192678),('Enderby Island',2191329)]:
    if w in s:return il.get(gid)
   return None
  a=a[a.interactionTypeName.eq('pollinates')&a.sourceTaxonRank.eq('species')&a.targetTaxonRank.eq('species')].copy()
  a['island_id']=a.locality.map(loc);a['species']=a.targetTaxonName;a['visitor']=a.sourceTaxonName;a['order']=a.visitor.map(ty.pollinatororder).fillna('');a['family']=a.visitor.map(ty.pollinatorfamily).fillna('');a['ref']='CMNZ2024_flower_specimen'
  add['NZMuseum_sensitivity']=make(a,'CMNZ2024')
 # Terceira five habitat networks: related publications identify Terceira, but
 # thesis network IDs are not directly identified, so only a sensitivity.
 add['Terceira_sensitivity']=dore({i:3372530 for i in range(386,391)},'Picanço2018')
 primary=[];sens=[];alll=l
 for k,a in add.items():
  # Count unique edges against cumulatively integrated full network.
  z=a.merge(alll[K].drop_duplicates(),on=K,how='left',indicator=True);q=z[z._merge.eq('left_only')][l.columns].drop_duplicates(K)
  receipt['sources'][k]=dict(native_edges=len(a[K].drop_duplicates()),novel_edges=len(q),islands=q.island_id.nunique(),plants=q.species.nunique(),classified_edges=int(q.guild.ne('unresolved').sum()))
  if k.endswith('sensitivity'):sens.append(q)
  else:primary.append(q)
  alll=pd.concat([alll,q],ignore_index=True)
 q=pd.concat(primary,ignore_index=True);q.to_csv(O/'primary_new_edges.csv.gz',index=False);pd.concat(sens,ignore_index=True).to_csv(O/'sensitivity_new_edges.csv.gz',index=False)
 receipt['primary_edges']=len(l)+len(q);receipt['primary_islands']=pd.concat([l,q]).island_id.nunique()
 receipt['all_edges']=len(alll[K].drop_duplicates())
 (O/'source_receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
def load(mode='primary'):
 n,l,reg=v.load('bee_union' if mode=='bee_union' else 'primary')
 q=pd.read_csv(O/'primary_new_edges.csv.gz',dtype={'island_id':str},keep_default_na=False)
 if mode=='sensitivity':q=pd.concat([q,pd.read_csv(O/'sensitivity_new_edges.csv.gz',dtype={'island_id':str},keep_default_na=False)])
 l=pd.concat([l,q[l.columns]],ignore_index=True)
 known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(reg.items()),columns=['visitor_key','guild'])]).drop_duplicates();known=known[~known.guild.isin(['unresolved',''])];known=known[~known.visitor_key.duplicated(keep=False)]
 reg=known.set_index('visitor_key').guild.to_dict()
 return n,l.drop_duplicates(K),reg
def run():
 b=j.base;b.O=O
 def read(n,l,reg):
  nn,ll,rr=load('primary');return ll,rr,dict(json.loads((O/'source_receipt.json').read_text()))
 b.read_sources=read;b.main()
if __name__=='__main__':
 if len(sys.argv)>1:run()
 else:main()
