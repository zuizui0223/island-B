"""Exact positive field records, original data and explicit island name joins.
Restricted bee-only records are sensitivity, not estimates of whole community FD.
Caribbean table 1 excludes § nonpollinating and unidentified visitors from named identity."""
import pathlib,sys,json,pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v202'))
from integrate202 import load as prior,P,j,K
O=P/'v208_owner';O.mkdir(exist_ok=True)
# Marten-Rodriguez et al. 2015, Table 1 (source names, binomials of known effective visitors).
# Correct printing variants maugaeus/maugeus to source spelling used on preceding page.
TABLE=[
('Jamaica','Gesneria acaulis','Anthracothorax mango','bird'),('Jamaica','Gesneria calycosa','Phyllonicteris aphylla','bat'),
('Puerto Rico','Gesneria citrina','Chlorostilbon maugeus','bird'),('Puerto Rico','Gesneria cuneifolia','Chlorostilbon maugeus','bird'),
('Hispaniola','Gesneria decapleura','Chlorostilbon swainsonii','bird'),('Hispaniola','Gesneria fruticosa','Phyllonicteris poeyi','bat'),
('Cuba','Gesneria heterochroa','Chlorostilbon ricordii','bird'),('Cuba','Gesneria heterochroa','Setophaga caerulescens','bird'),
('Hispaniola','Gesneria pedicellaris','Chlorostilbon swainsonii','bird'),('Puerto Rico','Gesneria pedunculosa','Monophyllus redmani','bat'),
('Puerto Rico','Gesneria pedunculosa','Coereba flaveola','bird'),
('Hispaniola','Gesneria pulverulenta','Chlorostilbon swainsonii','bird'),('Cuba','Gesneria purpurascens','Chlorostilbon ricordii','bird'),
('Hispaniola','Gesneria quisqueyana','Monophyllus redmani','bat'),('Hispaniola','Gesneria quisqueyana','Chlorostilbon swainsonii','bird'),
('Puerto Rico','Gesneria reticulata','Chlorostilbon maugeus','bird'),('St. Lucia','Gesneria ventricosa','Eulampis jugularis','bird'),
('Cuba','Gesneria viridiflora','Monophyllus redmani','bat'),('Cuba','Gesneria viridiflora','Chlorostilbon ricordii','bird'),
('Puerto Rico','Gesneria viridiflora','Monophyllus redmani','bat'),('Puerto Rico','Gesneria viridiflora','Chlorostilbon maugeus','bird'),
('Hispaniola','Rhytidophyllum asperum','Chlorostilbon swainsonii','bird'),('Puerto Rico','Rhytidophyllum auriculatum','Monophyllus redmani','bat'),
('Puerto Rico','Rhytidophyllum auriculatum','Chlorostilbon maugeus','bird'),('Puerto Rico','Rhytidophyllum auriculatum','Coereba flaveola','bird'),
('Cuba','Rhytidophyllum exsertum','Monophyllus redmani','bat'),('Cuba','Rhytidophyllum exsertum','Chlorostilbon ricordii','bird'),
('Hispaniola','Rhytidophyllum grandiflorum','Chlorostilbon swainsonii','bird'),('Hispaniola','Rhytidophyllum leucomallon','Monophyllus redmani','bat'),
('Hispaniola','Rhytidophyllum leucomallon','Anthracothorax dominicus','bird'),('Hispaniola','Rhytidophyllum leucomallon','Chlorostilbon swainsonii','bird'),
('Cuba','Rhytidophyllum minus','Monophyllus redmani','bat'),('Cuba','Rhytidophyllum minus','Chlorostilbon ricordii','bird'),
('Hispaniola','Rhytidophyllum vernicosum','Chlorostilbon swainsonii','bird')]
# Kratochwil & Schwabe 2018 pp.1239,1241-1242, explicitly documented
# positives and graph wide bands; no thin/ambiguous line reconstruction.
PORTO=[
('Cakile maritima','Andrena portosanctana'),('Cakile maritima','Amegilla quadrifasciata'),('Cakile maritima','Osmia latreillei'),
('Crambe fruticosa','Andrena dourada'),('Echium portosanctensis','Bombus terrestris'),('Echium nervosum','Bombus terrestris'),
('Echium portosanctensis','Amegilla quadrifasciata'),('Echium nervosum','Amegilla quadrifasciata'),
('Lotus glaucus','Amegilla quadrifasciata'),('Oxalis pes-caprae','Amegilla quadrifasciata'),
('Mesembryanthemum crystallinum','Amegilla quadrifasciata'),('Malva parviflora','Amegilla quadrifasciata')]
def main():
 n,l,reg=prior();geo=pd.read_csv(P/'v207_owner/origin_crosswalk.csv').dropna(subset=['geo_entity'])
 loc=geo[~geo.geo_entity.duplicated(keep=False)].set_index('geo_entity').island_id.to_dict()
 alias=pd.read_csv(P/'v191_aliases.csv')[['provided','resolved']].dropna().drop_duplicates();alias=alias[~alias.provided.duplicated(keep=False)].set_index('provided').resolved.to_dict()
 sp=set(n.species)
 def make(q,ref,src):
  q=q.copy();q['island_id']=q.island.map(loc);q['source_species']=j.names(q.species);q['species']=q.source_species.where(q.source_species.isin(sp),q.source_species.map(alias).where(q.source_species.map(alias).isin(sp)))
  q['visitor']=j.names(q.visitor);z=q.dropna(subset=['island_id','species','visitor']).merge(n,on=['island_id','species'],validate='many_to_one')
  z['plant_key']=z.species.map(lambda k:j.ident('plant',k));z['visitor_key']=z.visitor.map(lambda k:j.ident('visitor',k));old=z.visitor_key.map(reg)
  z['guild']=z.guild.where(z.guild.ne('unresolved'),old.fillna('unresolved'))
  # Harmonize bat to existing named guild only if present; otherwise a valid class label.
  z.loc[old.notna()&z.guild.ne(old),'guild']=old[old.notna()&z.guild.ne(old)]
  z['plant_genus']=z.genus;z['study']=j.ident('reference',ref);z['provider']=j.ident('provider',src);z['relation']='flower'
  return z[l.columns].drop_duplicates(K)
 a=pd.DataFrame(TABLE,columns=['island','species','visitor','guild']);a['guild']=a.guild.map({'bird':'flower_visiting_birds','bat':'flower_visiting_bats'})
 b=pd.DataFrame(PORTO,columns=['species','visitor']).assign(island='Porto Santo');b['guild']=np.where(b.visitor.str.startswith('Bombus'),'bombus','non_bombus_bees')
 d=pd.read_csv(P/'v198_sources/dore/network interaction data.txt',sep='\t',encoding='latin1',low_memory=False);d=d[d.id_network.eq(75)].copy()
 d['species']=j.names(d.plantgenus+' '+d.plantspecies);d['visitor']=j.names(d.pollinatorgenus+' '+d.pollinatorspecies);d['island']="O'ahu Island (incl. Mokoli'i Islet)"
 d['guild']=[j.guild(o,str(v).split()[0],'',reg.get(j.ident('visitor',v)) if pd.notna(v) else None) for o,v in zip(d.pollinatororder,d.visitor)]
 rec={'base_edges':len(l),'base_islands':l.island_id.nunique(),'sources':{}}
 primary=[];sens=[];total=l
 for src,q,ref,mode in [('Caribbean2015',a,'10.1111/1365-2745.12457','primary'),('Oahu2016',d,'10.2984/70.4.2','primary'),('PortoSanto2018',b,'KratochwilSchwabe2018 Fig4','bee_only')]:
  v=make(q,ref,src);t=v.merge(total[K],on=K,how='left',indicator=True);add=t[t._merge.eq('left_only')][l.columns].drop_duplicates(K)
  rec['sources'][src]=dict(raw_named_rows=len(q.dropna(subset=['species','visitor'])),native_edges=len(v),novel_edges=len(add),native_plants=v.species.nunique(),native_islands=v.island_id.nunique(),mode=mode)
  total=pd.concat([total,add],ignore_index=True)
  (primary if mode=='primary' else sens).append(add)
 p=pd.concat(primary);s=pd.concat(sens);p.to_csv(O/'primary_new_edges.csv.gz',index=False);s.to_csv(O/'bee_only_new_edges.csv.gz',index=False)
 rec.update(primary_edges=len(l)+len(p),primary_islands=pd.concat([l,p]).island_id.nunique(),bee_only_edges=len(s))
 (O/'source_receipt.json').write_text(json.dumps(rec,indent=2));print(rec,flush=True)
def load(mode='primary'):
 n,l,reg=prior()
 q=pd.read_csv(O/'primary_new_edges.csv.gz',keep_default_na=False,dtype={'island_id':str})
 if mode=='bee_only':q=pd.concat([q,pd.read_csv(O/'bee_only_new_edges.csv.gz',keep_default_na=False,dtype={'island_id':str})])
 l=pd.concat([l,q[l.columns]],ignore_index=True).drop_duplicates(K)
 c=pd.concat([l[['visitor_key','guild']],pd.DataFrame(reg.items(),columns=['visitor_key','guild'])]).drop_duplicates();c=c[c.guild.ne('unresolved')];c=c[~c.visitor_key.duplicated(keep=False)];return n,l,c.set_index('visitor_key').guild.to_dict()
if __name__=='__main__':main()
