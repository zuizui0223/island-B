"""Owner-side exact coordinate assignment for new published or annotation claims."""
import argparse,hashlib,io,json,pathlib,sys,zipfile
import geopandas as gpd
import pandas as pd
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
for v in [148,189,191]:sys.path.insert(0,str(ROOT/f'b_own_db_radiation_v{v}'))
from pool import native,load_network,ident
from recover import aliases
from seal import decrypt

def read_source(archive,key):
    with zipfile.ZipFile(archive) as z:
        receipt=json.loads(z.read('receipt.json')); sealed=z.read('source.sealed')
    assert hashlib.sha256(sealed).hexdigest()==receipt['sealed_sha256']
    with zipfile.ZipFile(io.BytesIO(decrypt(sealed,serialization.load_pem_private_key(key.read_bytes(),password=None)))) as z:
        q=pd.read_csv(z.open('claims.csv'),keep_default_na=False)
    assert len(q)==receipt['output_rows']
    return q,receipt

def join(p,q,o):
    n=native(p);l,_,_=load_network(p,n,True)
    l=pd.concat([l,pd.read_csv(p/'v191_owner/alias_new.csv.gz',dtype={'island_id':str},keep_default_na=False)],ignore_index=True)
    x=q[['latitude','longitude']].drop_duplicates().reset_index(drop=True);x['point_id']=x.index
    polys=gpd.read_file(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')[['island_id','geometry']].to_crs('EPSG:4326')
    points=gpd.GeoDataFrame(x,geometry=gpd.points_from_xy(x.longitude,x.latitude),crs='EPSG:4326')
    j=gpd.sjoin(points,polys,how='inner',predicate='within')[['point_id','island_id']].drop_duplicates()
    j=j[~j.point_id.duplicated(keep=False)]
    q=q.merge(x,on=['latitude','longitude'],validate='many_to_one').merge(j,on='point_id',validate='many_to_one')
    q['island_id']=q.island_id.astype(str)
    names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda x:x.species.map(lambda v:ident('plant',v)))
    a=aliases(p,n,p/'v191_aliases.csv')[0]
    direct=q.merge(names,on='plant_key',validate='many_to_one');direct=direct[direct.plant_genus.eq(direct.genus)]
    alias=q.merge(a,on='plant_key',validate='many_to_one');alias=alias[alias.plant_genus.eq(alias.alias_genus)].drop(columns=['alias','alias_genus'])
    alias['genus']=alias.species.str.split().str[0];alias['plant_genus']=alias.genus;alias['plant_key']=alias.species.map(lambda v:ident('plant',v))
    z=pd.concat([direct,alias],ignore_index=True).merge(n,on=['island_id','species','genus'],validate='many_to_one')
    keys=['island_id','plant_key','visitor_key']
    new=z.merge(l[keys].drop_duplicates(),on=keys,how='left',indicator=True);new=new[new._merge.eq('left_only')][l.columns].drop_duplicates()
    # Retain source rows for existing partners for provenance only in the archive,
    # not as independent new links in ecological models.
    s=pd.read_csv(p/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    s=s[s.origin_status.eq('native')][['island_id','species','endemic_status']].drop_duplicates()
    zz=new[['island_id','species']].drop_duplicates().merge(s,on=['island_id','species'],validate='one_to_one')
    r=dict(exact_polygon_claims=len(q),native_pairs=len(z[keys].drop_duplicates()),additional_pairs=len(new[keys].drop_duplicates()),islands=new.island_id.nunique(),endemic_species_island_rows=int(zz.endemic_status.eq('endemic').sum()))
    o.mkdir(parents=True,exist_ok=True);new.to_csv(o/'new_visit_links.csv.gz',index=False);(o/'join_receipt.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--archives',nargs='+',type=pathlib.Path,required=True);a.add_argument('--key',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args()
    q=[];r=[]
    for f in v.archives:
        d,receipt=read_source(f,v.key);q.append(d);r.append(receipt)
    v.out.mkdir(parents=True,exist_ok=True);(v.out/'source_receipts.json').write_text(json.dumps(r,indent=2))
    join(v.private,pd.concat(q,ignore_index=True).drop_duplicates(),v.out)
