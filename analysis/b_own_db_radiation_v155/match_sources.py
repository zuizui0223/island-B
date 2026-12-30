"""Owner-local exact site coordinates and source receipt checks. Never publish matched rows."""
import argparse,hashlib,io,json,pathlib,sys,tempfile,subprocess,zipfile
import pandas as pd
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v151'),str(ROOT/'b_own_db_radiation_v148')]
from globi_source import ident,sha,PIN,NROW
from seal import decrypt
FILES={'nonflower':'nonflower_positive_site_claims.csv','flower':'globi_positive_site_claims.csv','eu':'positive_site_claims.csv','wol':'positive_site_claims.csv'}
EXPECTED={'explicit_dispersal':445,'parasite':1126,'pathogen':582,'plant_consumption':83850}
def main(a):
    raw=pathlib.Path(a.archive).read_bytes();assert sha(raw)==a.archive_sha256
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        r=json.loads(z.read('receipt.json'));sealed=z.read('source_summary.sealed');assert sha(sealed)==r['sealed_sha256']
    if a.kind in ('flower','nonflower'):assert r['complete_scan'] and r['archive_sha256']==PIN and r['source_rows']['raw_rows']==NROW
    if a.kind=='nonflower':assert {z['relation']:z['claims'] for z in r['by_relation']}==EXPECTED
    key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),password=None)
    with zipfile.ZipFile(io.BytesIO(decrypt(sealed,key))) as z:d=pd.read_csv(z.open(FILES[a.kind]),keep_default_na=False)
    assert len(d)==r.get('distinct_cited_positive_site_link_claims',r.get('distinct_cited_positive_site_links'))
    c=d[['latitude','longitude']].drop_duplicates().reset_index(drop=True);c['location_key']=c.index
    with tempfile.TemporaryDirectory() as t:
        p=pathlib.Path(t)/'points.csv';m=pathlib.Path(t)/'matched.csv';c.to_csv(p,index=False)
        subprocess.run(['/usr/bin/python3',str(pathlib.Path(__file__).with_name('fast_points.py')),'--gpkg',a.gpkg,'--source',str(p),'--output',str(m)],check=True)
        c=c.merge(pd.read_csv(m,dtype={'island_id':str}),on='location_key',validate='one_to_one').drop(columns='location_key')
    d=d.merge(c,on=['latitude','longitude'],validate='many_to_one')
    d['site']=[ident('site',f'{s}|{x:.12g}|{y:.12g}') for s,x,y in d[['study','latitude','longitude']].itertuples(index=False,name=None)]
    d=d.drop(columns=['latitude','longitude'])
    d.to_csv(a.output,index=False,compression='gzip')
    r['exact_match']={'source_zip_sha256':a.archive_sha256,'matched_csv_sha256':sha(pathlib.Path(a.output).read_bytes()),'positive_site_link_claims':len(d),'islands':int(d.island_id.nunique()),'reference_keys':int(d.study.nunique()),'by_relation':{str(k):int(v) for k,v in d.relation.value_counts().items()}}
    pathlib.Path(a.receipt).write_text(json.dumps(r,indent=2,allow_nan=False));print('MATCH',a.kind,r['exact_match'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--kind',choices=FILES,required=True)
    for k in ['archive','archive-sha256','key','gpkg','output','receipt']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
