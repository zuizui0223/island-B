"""Public source acquisition only (no own roster or private key). Artifact receipts per source."""
import argparse,hashlib,json,pathlib,io,zipfile,sys,urllib.parse
import requests
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v148'))
from seal import encrypt
S=requests.Session();S.headers['User-Agent']='Island B published data retrieval (research; versioned sources)'
def get(url):
    r=S.get(url,timeout=(30,240));r.raise_for_status();return r
def zen(id,keys=None,maxbytes=300_000_000):
    meta=get(f'https://zenodo.org/api/records/{id}').json()
    assert int(meta['id'])==id
    files=[];raw={}
    for f in meta['files']:
        k=f['key'];size=int(f['size']);m=f['checksum']
        files.append({'name':k,'size':size,'checksum':m})
        if keys is not None and k not in keys:continue
        if size>maxbytes or (keys is None and not k.lower().endswith(('.csv','.tsv','.txt','.zip','.rda','.rds','.xlsx','.gz'))):continue
        b=get(f['links'].get('content') or f['links']['self']).content;assert len(b)==size
        method,chk=m.split(':');assert hashlib.new(method,b).hexdigest()==chk
        raw[k]=b
    if keys is not None:assert set(raw)==set(keys)
    return raw,{'source_doi':meta['doi'],'listed_files':files,'license':meta.get('metadata',{}).get('license')}
def dryad():
    root='https://datadryad.org';doi='doi:10.5061/dryad.44j0zpcbx';meta=get(root+'/api/v2/datasets/'+urllib.parse.quote(doi,safe='')).json()
    v=meta['_links']['stash:version']['href'];d=get(urllib.parse.urljoin(root,v)).json()
    fset=get(urllib.parse.urljoin(root,d['_links']['stash:files']['href'])).json()
    fs=fset['_embedded']['stash:files'];f=next(x for x in fs if x['path']=='metanetwork_data_and_code.zip')
    path=f['_links']['stash:download']['href'];b=get(urllib.parse.urljoin(root,path)).content
    assert b[:2]==b'PK';assert len(b)==f['size'] if 'size' in f else True
    return {f['path']:b},{'source_doi':'10.5061/dryad.44j0zpcbx','version':v,'file_metadata':f}
def pollimetry():
    repo='liamkendall/pollimetry';api='https://api.github.com/repos/'+repo
    info=get(api).json();commit=get(api+'/commits/'+info['default_branch']).json()['sha']
    tree=get(api+'/git/trees/'+commit+'?recursive=1').json()['tree']
    names=[x['path'] for x in tree if x['type']=='blob' and ('dataset' in x['path'].lower() or 'raw' in x['path'].lower()) and x['path'].lower().endswith(('.rda','.rdata','.csv','.tsv','.rds')) and x.get('size',0)<20_000_000]
    raw={n:get('https://raw.githubusercontent.com/'+repo+'/'+commit+'/'+urllib.parse.quote(n)).content for n in names}
    assert raw
    return raw,{'source_doi':'10.5281/zenodo.1313905','source_git_commit':commit,'retrieved_names':names}
def github_data(repo,ref=None):
    api='https://api.github.com/repos/'+repo
    meta=get(api).json();ref=ref or meta['default_branch'];commit=get(api+'/commits/'+ref).json()['sha']
    tree=get(api+'/git/trees/'+commit+'?recursive=1').json();assert not tree['truncated']
    files=[{'name':x['path'],'bytes':x.get('size',0)} for x in tree['tree'] if x['type']=='blob']
    raw={};n=0
    for f in files:
        name=f['name'];size=f['bytes'];ext=pathlib.Path(name).suffix.lower()
        if ext not in ('.csv','.tsv','.txt','.rda','.rdata','.rds','.xlsx','.r','.md','.zip') or size>80_000_000 or n+size>100_000_000:continue
        raw[name]=get('https://raw.githubusercontent.com/'+repo+'/'+commit+'/'+urllib.parse.quote(name)).content;n+=size
    return raw,{'source_repo':repo,'source_commit':commit,'listed_files':files}
def eu_original():
    base='https://raw.githubusercontent.com/joseblanuza/EuPPollNet/v1.3.0/Data/3_Final_data/'
    expected={'Interaction_data.csv.gz':'cde17692dc66946002e19026433d9db429357d28873a369d884941f71131db61','Metadata.csv':'adb396f31e7e7e3257425872b92d56c1051ca05849c6228a39675a71364d4833'}
    raw={k:get(base+k).content for k in expected}
    assert all(hashlib.sha256(raw[k]).hexdigest()==v for k,v in expected.items())
    return raw,{'source_doi':'10.5281/zenodo.15183272','source_pins':expected}
def run(source,out):
    out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=True)
    rec={'source':source,'status':'not_acquired'}
    try:
        if source=='fontaine':raw,m=zen(6630184,['network interaction data.txt','Readme.txt'])
        elif source=='noori':raw,m=zen(17736841,['GloBI_Bee_Plant_Interactions.csv'])
        elif source=='fricke':raw,m=dryad()
        elif source=='pollimetry':raw,m=pollimetry()
        elif source=='specialization':raw,m=zen(19118146,None,40_000_000)
        elif source=='fricke_mirror':raw,m=github_data('evancf/network-homogenization')
        elif source=='fricke_tidy':raw,m=github_data('evancf/mutualistic-network-db')
        elif source=='dore':raw,m=github_data('MaelDore/Pollination_networks','v.1.0.0')
        elif source=='eu_original':raw,m=eu_original()
        else:raise ValueError('source')
        assert raw
        rec.update(m,status='acquired',files=[{'name':k,'bytes':len(v),'sha256':hashlib.sha256(v).hexdigest()} for k,v in raw.items()])
        buf=io.BytesIO()
        with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
            for k,v in raw.items():z.writestr(k,v)
        pub=serialization.load_pem_public_key((ROOT/'b_own_db_radiation_v155'/'recipient_public.pem').read_bytes())
        b=encrypt(buf.getvalue(),pub);(out/'source.sealed').write_bytes(b);rec['sealed_sha256']=hashlib.sha256(b).hexdigest()
    except (requests.RequestException,ValueError,KeyError,StopIteration,AssertionError) as e:rec['error']=repr(e)[:600]
    (out/'receipt.json').write_text(json.dumps(rec,indent=2));print(rec['source'],rec['status'],rec.get('files'),rec.get('error'),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',required=True);p.add_argument('--out',required=True);a=p.parse_args();run(a.source,a.out)
