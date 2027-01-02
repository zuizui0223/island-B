"""Rebuild fixed v212 unique, classified named core from authenticated owner checkpoints."""
import pathlib,sys,pandas as pd,numpy as np,shutil,json
P=pathlib.Path('private_inputs');H=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(H/'b_own_db_radiation_v188'))
from expand import native,ident,registry,source,FAMILY
K=['island_id','plant_key','visitor_key']
O=P/'v214_owner';O.mkdir(exist_ok=True)
def base():
 n=native(P);names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda x:x.species.map(lambda v:ident('plant',v)))
 def load(f):
  d=pd.read_csv(P/f,keep_default_na=False,dtype={'island_id':str})
  if 'species' not in d:d=d.merge(names,on='plant_key',validate='many_to_one')
  return d[d.plant_genus.eq(d.genus)] if 'plant_genus' in d else d
 g=load('restore_v176/v176_network/global.csv.gz');l=load('restore_v183/v183_network/local.csv.gz').merge(n,on=['island_id','species','genus'],validate='many_to_one')
 (P/'v188_sources').mkdir(exist_ok=True);shutil.copy(P/'restore_v188/v188_sources/cyrille.tsv',P/'v188_sources/cyrille.tsv')
 x,r=source(P,n,l);l=pd.concat([l,x[l.columns]],ignore_index=True).drop_duplicates(K);rec={'v188':len(l)}
 for f in ['restore_v190/v189_source/new_local.csv.gz','restore_v191/v191_owner/alias_new.csv.gz','restore_v192/private_inputs/v192_owner/locality_new.csv.gz','restore_v193/private_inputs/v193_owner/all_new_links.csv.gz','restore_v196/v196_owner/ogasawara_new_links.csv.gz','restore_v198/owner/new_edges.csv.gz','restore_v199/owner/v199_owner/new_edges.csv.gz','restore_v201/v201_owner/primary_new_edges.csv.gz','restore_v202/v202_owner/primary_new_edges.csv.gz','restore_v208/v208_owner/primary_new_edges.csv.gz','restore_v210/v210_owner/annotation_new_edges.csv.gz','restore_v211/v211_owner/new_named_edges.csv.gz','restore_v212/v212_owner/extra_named_edges.csv.gz']:
  d=load(f).merge(n,on=['island_id','species','genus'],validate='many_to_one');l=pd.concat([l,d[l.columns]],ignore_index=True).drop_duplicates(K);rec[f.split('/')[0]]=len(l)
 reg=registry(g,l);print(rec,flush=True)
 return n,l,reg,rec
if __name__=='__main__':
 n,l,reg,rec=base();l.to_csv(O/'base_edges.csv.gz',index=False);(O/'base_registry.json').write_text(json.dumps(reg));print(len(l),l.island_id.nunique(),len(l[['island_id','species']].drop_duplicates()))
