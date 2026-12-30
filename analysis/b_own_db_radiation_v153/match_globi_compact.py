"""Owner-local compact exact geographic link for the authenticated v151 artifact.
Two streaming CSV passes; stage only unique source coordinates, persist only
inside-island hashed claims in gzip, not the full decrypted source table.
"""
import argparse,hashlib,io,json,os,pathlib,subprocess,sys,tempfile,zipfile
import pandas as pd
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v151'),str(ROOT/'b_own_db_radiation_v148')]
from globi_source import ident,sha,PIN,NROW
from seal import decrypt
def main(a):
    os.umask(0o077)
    raw=pathlib.Path(a.archive).read_bytes();assert sha(raw)==a.archive_sha256
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        r=json.loads(z.read('receipt.json'));sealed=z.read('source_summary.sealed');assert sha(sealed)==r['sealed_sha256']
    assert r['complete_scan'] and r['archive_sha256']==PIN and r['source_rows']['raw_rows']==NROW
    key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),password=None)
    inner=io.BytesIO(decrypt(sealed,key));del sealed,raw
    with zipfile.ZipFile(inner) as z:
        f='globi_positive_site_claims.csv';coords=set();total=0
        for d in pd.read_csv(z.open(f),usecols=['latitude','longitude'],chunksize=200000):
            total+=len(d);coords.update(d.drop_duplicates().itertuples(index=False,name=None))
        assert total==r['distinct_cited_positive_site_link_claims']
        c=pd.DataFrame(sorted(coords),columns=['latitude','longitude']);c['location_key']=range(len(c))
        with tempfile.TemporaryDirectory() as tmp:
            p=pathlib.Path(tmp)/'points.csv';m=pathlib.Path(tmp)/'matched.csv';c.to_csv(p,index=False)
            subprocess.run(['/usr/bin/python3',str(ROOT/'b_own_db_radiation_v150'/'match_external_geography.py'),'--gpkg',a.gpkg,'--source',str(p),'--output',str(m)],check=True)
            m=pd.read_csv(m,dtype={'island_id':str});c=c.merge(m,on='location_key',validate='one_to_one').drop(columns='location_key')
        n=0;islands=set();studies=set();sites=set()
        import gzip
        with gzip.open(a.output,'wt',encoding='utf-8',newline='') as out:
            for d in pd.read_csv(z.open(f),chunksize=200000):
                d=d.merge(c,on=['latitude','longitude'],validate='many_to_one')
                if not len(d):continue
                d['network']=d.study
                d['site']=[ident('site',f'{s}|{s}|{x:.12g}|{y:.12g}') for s,x,y in d[['study','latitude','longitude']].itertuples(index=False,name=None)]
                d=d.drop(columns=['latitude','longitude'])
                d.to_csv(out,index=False,header=n==0)
                n+=len(d);islands.update(d.island_id);studies.update(d.study);sites.update(d.site)
        assert n>0 and n<=total
    r['exact_match']={'positive_site_link_claims':n,'islands':len(islands),'study_keys':len(studies),'site_keys':len(sites),'network_keys':len(studies),'source_zip_sha256':a.archive_sha256,'matched_csv_sha256':sha(pathlib.Path(a.output).read_bytes())}
    pathlib.Path(a.receipt).write_text(json.dumps(r,indent=2,allow_nan=False))
    print('GLOBI_EXACT_MATCH',r['exact_match'])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('archive','archive-sha256','key','gpkg','output','receipt'):p.add_argument('--'+k,required=True)
    main(p.parse_args())
