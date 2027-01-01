"""Integrate four-island field source; exact owner native roster for global panel.
Small islands absent from owner polygons remain source-local only."""
import sys,pathlib,json,zipfile,itertools
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v201'))
import integrate as prev
v=prev.v;j=v.j;P=prev.P;K=prev.K;O=P/'v202_owner';O.mkdir(exist_ok=True);S=P/'v202_sources'
LOC={'A_Chichijima':2113732,'B_Hahajima':2112838,'C_Anijima':2113104,'D_Ototojima':2111315}
GROUP={'Apoidea':'non_bombus_bees','Wasps':'nonbee_hymenoptera','Formicidae':'nonbee_hymenoptera','Diptera':'diptera','Lepidoptera':'lepidoptera','Coleoptera':'beetle','Aves':'flower_visiting_birds'}
def source():
 n,l,reg=prev.load()
 x=pd.read_excel(next((S/'ogasawara').glob('*.xlsx')))
 gx=pd.read_csv(zipfile.ZipFile(P/'recovered_191/v191_gazetteer.zip').open('island_names.csv.gz'),compression='gzip',low_memory=False)
 g=gx[gx.geoname_id.isin(LOC.values())&gx.country.eq('JP')][['geoname_id','latitude','longitude']].drop_duplicates().rename(columns={'geoname_id':'point_id'})
 assert len(g)==4 and not g.point_id.duplicated().any()
 im=j.exact_points(g,P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg').set_index('point_id').island_id.to_dict()
 x['island_id']=x.Island.map(LOC).map(im)
 rec={'base_edges':len(l),'base_islands':l.island_id.nunique(),'raw_rows':len(x),'raw_counts':int(x['N.Int'].sum()),'island_point_matches':{k:(v in im) for k,v in LOC.items()}}
 assert set(x.Island)==set(LOC)
 x=x[x.Poll_sp.ne('No_pollinator')&x['N.Int'].gt(0)].copy()
 x['sp_source']=j.names(x.Plant_sp.str.replace('_',' ',regex=False));x['visitor']=j.names(x.Poll_sp.str.replace('_',' ',regex=False))
 x['guild']=x.Ord_Fam.map(GROUP).fillna('unresolved')
 x['visitor_key']=x.visitor.map(lambda k:j.ident('visitor',k) if pd.notna(k) else None)
 x['source_guild']=x.guild
 # Reuse old classifications only if consistent with named source; reject conflicts.
 old=x.visitor_key.map(reg)
 bad=x.guild.ne('unresolved')&old.notna()&x.guild.ne(old)
 x.loc[bad,'guild']='unresolved'
 x.loc[x.guild.eq('unresolved')&~bad&old.notna(),'guild']=old
 rec['taxonomic_guild_conflict_rows']=int(bad.sum())
 rec['positive_rows']=len(x);rec['positive_counts']=int(x['N.Int'].sum())
 rec['named_plant_visitor_rows']=int(x.sp_source.notna().mul(x.visitor.notna()).sum())
 # Accept source scientific name or unambiguous existing owner synonym.
 alias=pd.read_csv(P/'v191_aliases.csv').dropna(subset=['provided','resolved'])[['provided','resolved']].drop_duplicates()
 alias=alias[~alias.provided.duplicated(keep=False)].set_index('provided').resolved.to_dict()
 native=set(n.species);x['species']=x.sp_source.where(x.sp_source.isin(native),x.sp_source.map(alias).where(x.sp_source.map(alias).isin(native)))
 # Source preserves site-season and original morphospecies names; global only
 # positive binomial pairs with mapped native roster. No cross-island identity
 # assigned to unclassified morphospecies.
 x.to_csv(O/'ogasawara_raw_positive.csv.gz',index=False)
 a=x.dropna(subset=['species','visitor','island_id']).merge(n,on=['island_id','species'],validate='many_to_one')
 a['plant_key']=a.species.map(lambda k:j.ident('plant',k));a['plant_genus']=a.genus
 a['study']=j.ident('reference','10.5281/zenodo.19221853');a['provider']=j.ident('provider','Quitian2026');a['relation']='flower'
 a=a[l.columns].drop_duplicates(K)
 new=a.merge(l[K].drop_duplicates(),on=K,how='left',indicator=True);new=new[new._merge.eq('left_only')][l.columns]
 new.to_csv(O/'primary_new_edges.csv.gz',index=False)
 allnew=pd.concat([l,new]).drop_duplicates(K)
 rec.update(native_edges=len(a),native_plants=a.species.nunique(),native_islands=a.island_id.nunique(),novel_edges=len(new),new_islands=allnew.island_id.nunique(),primary_edges=len(allnew),classifiable_novel_edges=int(new.guild.ne('unresolved').sum()))
 rec['island_public_counts']={k:{'named_plant_visitor_pairs':len(w.dropna(subset=['sp_source','visitor'])[['sp_source','visitor']].drop_duplicates()),'raw_visits':int(w['N.Int'].sum()),'raw_plants':w.Plant_sp.nunique(),'raw_partners':w.Poll_sp.nunique()} for k,w in x.groupby('Island')}
 # Native/carrier-specific information retained in derived checkpoint only.
 a.to_csv(O/'ogasawara_native_edges.csv.gz',index=False)
 (O/'source_receipt.json').write_text(json.dumps(rec,indent=2));print(rec,flush=True)
def load(mode='primary'):
 n,l,reg=prev.load(mode)
 q=pd.read_csv(O/'primary_new_edges.csv.gz',dtype={'island_id':str},keep_default_na=False)
 l=pd.concat([l,q[l.columns]],ignore_index=True).drop_duplicates(K)
 known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(reg.items()),columns=['visitor_key','guild'])]).drop_duplicates()
 known=known[~known.guild.isin(['unresolved',''])];known=known[~known.visitor_key.duplicated(keep=False)]
 return n,l,known.set_index('visitor_key').guild.to_dict()
def run():
 b=j.base;b.O=O
 def read(n,l,reg):
  nn,ll,rr=load();return ll,rr,dict(json.loads((O/'source_receipt.json').read_text()))
 b.read_sources=read;b.main()
if __name__=='__main__':
 if len(sys.argv)>1:run()
 else:source()
