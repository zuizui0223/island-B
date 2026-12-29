"""Protected owner-local source matching. Does not export identifiers."""
import argparse,hashlib,io,json,os,pathlib,subprocess,sys,tempfile,zipfile
import pandas as pd
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v151'),str(ROOT/'b_own_db_radiation_v148')]
from globi_source import ident,sha
from seal import decrypt
def main(a):
    os.umask(0o077)
    raw=pathlib.Path(a.archive).read_bytes();assert sha(raw)==a.archive_sha256
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        r=json.loads(z.read('receipt.json'));sealed=z.read('source_summary.sealed');assert sha(sealed)==r['sealed_sha256']
    key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),password=None)
    with zipfile.ZipFile(io.BytesIO(decrypt(sealed,key))) as z:
        f=next(x for x in z.namelist() if x.endswith('_claims.csv'))
        d=pd.read_csv(z.open(f))
    if 'network' not in d:d['network']=d.study
    # Define a shared locality by exact original study/network and coordinate.
    # Coordinates never write to the persistent matched table.
    d['site']= [ident('site',f'{s}|{n}|{x:.12g}|{y:.12g}') for s,n,x,y in d[['study','network','latitude','longitude']].itertuples(index=False,name=None)]
    with tempfile.TemporaryDirectory() as tmp:
        p=pathlib.Path(tmp)/'source.csv';d.to_csv(p,index=False)
        subprocess.run(['/usr/bin/python3',str(ROOT/'b_own_db_radiation_v150'/'match_external_geography.py'),'--gpkg',a.gpkg,'--source',str(p),'--output',a.output],check=True)
    out=pd.read_csv(a.output,dtype={'island_id':str})
    assert not {'latitude','longitude'}&set(out) and len(out)<=len(d)
    r['exact_match']={'positive_site_link_claims':len(out),'islands':int(out.island_id.nunique()),'study_keys':int(out.study.nunique()),'site_keys':int(out.site.nunique()),'network_keys':int(out.network.nunique()),'source_zip_sha256':a.archive_sha256,'matched_csv_sha256':sha(pathlib.Path(a.output).read_bytes())}
    pathlib.Path(a.receipt).write_text(json.dumps(r,indent=2,allow_nan=False))
    print('EXACT_MATCH',r['exact_match'])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('archive','archive-sha256','key','gpkg','output','receipt'):p.add_argument('--'+k,required=True)
    main(p.parse_args())
