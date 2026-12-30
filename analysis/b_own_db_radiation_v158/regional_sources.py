"""Acquire fixed public regional trait originals (no private target names sent).
Retain source files inside sealed archive; on any access restriction fail honestly.
"""
import argparse,hashlib,io,json,pathlib,sys,zipfile
from urllib.parse import quote
import requests
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v148'))
from seal import encrypt
DRYAD={'canary_morphology':'10.5061/dryad.wdbrv15r1','aride_visits':'10.5061/dryad.44j0zpcww'}
def get(u):
    r=requests.get(u,timeout=(30,120));r.raise_for_status();return r.content
def main(a):
    p=pathlib.Path(a.out);p.mkdir(parents=True,exist_ok=True);files={};receipts={}
    # Exact source IDs fixed before acquisition. Public API only.
    for k,doi in DRYAD.items():
        api='https://datadryad.org/api/v2/datasets/'+quote('doi:'+doi,safe='')
        try:
            md=get(api);m=json.loads(md);assert doi.lower() in str(m.get('identifier','')).lower()
            b=get(api+'/download')
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                assert z.testzip() is None
                members=[{'name':x.filename,'size':x.file_size} for x in z.infolist()]
            files[k+'.zip']=b;files[k+'_metadata.json']=md
            receipts[k]={'status':'acquired','doi':doi,'sha256':hashlib.sha256(b).hexdigest(),'members':members}
        except (requests.RequestException,ValueError,AssertionError,zipfile.BadZipFile) as e:
            receipts[k]={'status':'unavailable','doi':doi,'error_type':type(e).__name__,'http_status':getattr(getattr(e,'response',None),'status_code',None)}
    try:
        from xml.etree import ElementTree as ET
        u='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3489146/fullTextXML'
        b=get(u);root=ET.fromstring(b);tables=root.findall('.//table-wrap')
        assert len(tables)>0
        files['galapagos_review.xml']=b;receipts['galapagos_review']={'status':'acquired','pmcid':'PMC3489146','sha256':hashlib.sha256(b).hexdigest(),'tables':len(tables)}
    except (requests.RequestException,ValueError,AssertionError,ET.ParseError) as e:
        receipts['galapagos_review']={'status':'unavailable','pmcid':'PMC3489146','error_type':type(e).__name__,'http_status':getattr(getattr(e,'response',None),'status_code',None)}
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        for k,v in files.items():z.writestr(k,v)
    sealed=encrypt(buf.getvalue(),serialization.load_pem_public_key(pathlib.Path(a.public_key).read_bytes()))
    (p/'regional_sources.sealed').write_bytes(sealed)
    receipt={'source_receipts':receipts,'sealed_sha256':hashlib.sha256(sealed).hexdigest(),'scope':'source originals only; no private data, no automatic trait extraction; sources requiring credentials/access remain unavailable'}
    (p/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--out',required=True);a.add_argument('--public-key',required=True);main(a.parse_args())
