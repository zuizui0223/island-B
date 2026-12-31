"""Owner-side explicit island name to polygon mapping via public GeoNames.
The source location must exactly match a non-homonymous individual island
name, whose gazetteer point lies inside one GSHHG polygon. No nearest point,
species range allocation, archipelago-wide expansion, or fuzzy name guessing.
"""
import argparse,pathlib,json,sys,unicodedata
import geopandas as gpd,pandas as pd
HERE=pathlib.Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'b_own_db_radiation_v189')]
from pool import native,load_network,ident
from recover import aliases
def norm(x):return ' '.join(unicodedata.normalize('NFC',x).casefold().split())
def run(p,loc,gaz,out,external=None):
    n=native(p);l,reg,_=load_network(p,n,True)
    d=pd.read_csv(loc,keep_default_na=False);g=pd.read_csv(gaz,keep_default_na=False,dtype={'geoname_id':str})
    g=g[~g.nonisland_homonym&~g.island_homonym].copy()
    assert not g.name.duplicated().any()
    d['name']=d.locality.map(norm);q=d.merge(g,on='name',validate='many_to_one')
    x=q[['geoname_id','latitude','longitude']].drop_duplicates()
    xx=gpd.GeoDataFrame(x,geometry=gpd.points_from_xy(x.longitude,x.latitude),crs='EPSG:4326')
    y=gpd.read_file(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')[['island_id','geometry']].to_crs('EPSG:4326')
    j=gpd.sjoin(xx,y,how='inner',predicate='within')[['geoname_id','island_id']].drop_duplicates()
    j=j[~j.geoname_id.duplicated(keep=False)]
    q=q.merge(j,on='geoname_id',validate='many_to_one')
    q['island_id']=q.island_id.astype(str)
    names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda x:x.species.map(lambda v:ident('plant',v)))
    a=aliases(p,n,external)[0]
    direct=q.merge(names,on='plant_key',validate='many_to_one');direct=direct[direct.plant_genus.eq(direct.genus)]
    alias=q.merge(a,on='plant_key',validate='many_to_one');alias=alias[alias.plant_genus.eq(alias.alias_genus)].drop(columns=['alias','alias_genus'])
    alias['genus']=alias.species.str.split().str[0];alias['plant_genus']=alias.genus;alias['plant_key']=alias.species.map(lambda v:ident('plant',v))
    q1=pd.concat([direct,alias],ignore_index=True).merge(n,on=['island_id','species','genus'],validate='many_to_one')
    keys=['island_id','plant_key','visitor_key']
    new=q1.merge(l[keys].drop_duplicates(),on=keys,how='left',indicator=True);new=new[new._merge.eq('left_only')]
    s=pd.read_csv(p/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    s=s[s.origin_status.eq('native')][['island_id','species','endemic_status']].drop_duplicates()
    unique=new[['island_id','species']].drop_duplicates().merge(s,on=['island_id','species'],validate='one_to_one')
    r=dict(raw_named_claims=len(d),matched_unique_island_names=q.name.nunique(),exact_polygon_claims=len(q),native_pairs=len(q1[keys].drop_duplicates()),addition_pairs=len(new[keys].drop_duplicates()),new_islands=new.island_id.nunique(),additional_endemic_species_island_rows=int(unique.endemic_status.eq('endemic').sum()))
    out.mkdir(parents=True,exist_ok=True);new[l.columns].drop_duplicates().to_csv(out/'locality_new.csv.gz',index=False)
    (out/'locality_receipt.json').write_text(json.dumps(r,indent=2,default=lambda x:x.item()));print(r)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--locality',type=pathlib.Path,required=True);a.add_argument('--gazetteer',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--external',type=pathlib.Path);v=a.parse_args()
    run(v.private,v.locality,v.gazetteer,v.out,v.external)
