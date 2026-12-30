"""Public past-connectivity source; not a geological-origin classification."""
import argparse,hashlib,pathlib,json,requests,pandas as pd
DOI='10.5061/dryad.fv94v'
FILES={'Weigelt_etal_2013_PNAS_islanddata.csv':'efb0c3f48956ef57ab2fd718752e897e','README_for_Weigelt_etal_2013_PNAS_islanddata.pdf':'99c9ae1ddb10481164c202b91ad25850'}
def main(out):
    out.mkdir(parents=True,exist_ok=True);r=requests.get('https://zenodo.org/api/records/4971536',timeout=90);r.raise_for_status();j=r.json();assert j['doi']==DOI
    rr={}
    for f in j['files']:
        k=f['key']
        if k not in FILES:continue
        r=requests.get(f['links']['self'],timeout=120);r.raise_for_status();b=r.content
        assert hashlib.md5(b).hexdigest()==FILES[k]
        (out/k).write_bytes(b);rr[k]={'md5':FILES[k],'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
    assert set(rr)==set(FILES)
    # Schema inspection only. Method/data dictionary must be read before analysis.
    df=pd.read_csv(out/'Weigelt_etal_2013_PNAS_islanddata.csv',sep=None,engine='python',encoding='latin1')
    assert len(df)==17883
    receipt={'doi':DOI,'source_files':rr,'source_rows':len(df),'schema':[str(x) for x in df.columns]}
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);main(p.parse_args().out)
