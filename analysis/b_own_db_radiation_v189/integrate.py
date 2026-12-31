"""Verify/decrypt full-source GitHub artifact, exact island polygons locally.
No private own-DB names or geography are transmitted to the public source.
"""
import argparse,pathlib,zipfile,io,hashlib,json,subprocess,sys
import pandas as pd
from cryptography.hazmat.primitives import serialization
HERE=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'b_own_db_radiation_v148'))
from seal import decrypt
PIN='021a206a1459bcca7e251c73f5bd180fc3ac342a09c499855fe42e21fc09edcf'
def main(p,archive):
    with zipfile.ZipFile(archive) as z:
        names=z.namelist()
        r=json.loads(z.read(next(f for f in names if f.endswith('receipt.json'))))
        raw=z.read(next(f for f in names if f.endswith('source_summary.sealed')))
    assert r['complete_scan'] and r['archive_sha256']==PIN and r['source_doi']=='10.5281/zenodo.22691479'
    assert hashlib.sha256(raw).hexdigest()==r['sealed_sha256']
    key=serialization.load_pem_private_key((p/'key.pem').read_bytes(),None)
    with zipfile.ZipFile(io.BytesIO(decrypt(raw,key))) as z:
        d=pd.read_csv(z.open('globi_positive_site_claims.csv'),keep_default_na=False)
    assert len(d)==r['distinct_cited_positive_site_link_claims']
    out=p/'v189_source';out.mkdir(exist_ok=True)
    c=d[['latitude','longitude']].drop_duplicates().reset_index(drop=True);c['location_key']=c.index
    c.to_csv(out/'coordinates.csv',index=False)
    subprocess.run(['/usr/bin/python3',str(HERE.parent/'b_own_db_radiation_v155/fast_points.py'),'--gpkg',str(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'),'--source',str(out/'coordinates.csv'),'--output',str(out/'matched.csv')],check=True)
    c=c.merge(pd.read_csv(out/'matched.csv',dtype={'island_id':str}),on='location_key',validate='one_to_one')
    l=d.merge(c.drop(columns='location_key'),on=['latitude','longitude'],validate='many_to_one')
    l['relation']=l.relation.replace({'flower_visit':'flower'})
    cols=['island_id','plant_genus','plant_key','visitor_key','guild','study','provider','relation']
    l=l[cols].drop_duplicates()
    l.to_csv(out/'new_local.csv.gz',index=False)
    report={'source':r,'exact_matched_claims':len(l),'islands':l.island_id.nunique(),'source_archive_sha256':hashlib.sha256(pathlib.Path(archive).read_bytes()).hexdigest(),'exact_matched_points':len(c)}
    (out/'local_receipt.json').write_text(json.dumps(report,indent=2));print(json.dumps(report),flush=True)
if __name__=='__main__':
    q=argparse.ArgumentParser();q.add_argument('--private',type=pathlib.Path,required=True);q.add_argument('--archive',type=pathlib.Path,required=True);v=q.parse_args();main(v.private,v.archive)
