"""Versioned public floral/reward and pollinator morphology inputs. No owner records."""
import pathlib,json,hashlib,concurrent.futures,urllib.parse
import requests
P=pathlib.Path('b_v200_sources');P.mkdir(exist_ok=True)
def get(url):
    r=requests.get(url,timeout=(12,75),headers={'User-Agent':'IslandB reproducible ecology data'});r.raise_for_status();return r.content
def save(d,name,b):
    f=d/pathlib.Path(name).name;f.write_bytes(b);return dict(name=f.name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
def zenodo(d,rec):
    v=json.loads(get('https://zenodo.org/api/records/'+rec));(d/'metadata.json').write_text(json.dumps(v,indent=2))
    a=[]
    for f in v.get('files',[]):
        if f['size']>100_000_000:continue
        try:
            b=get(f['links']['self']);h,x=f['checksum'].split(':');assert len(b)==f['size'] and hashlib.new(h,b).hexdigest()==x
            a.append(save(d,f['key'],b))
        except Exception as e:a.append(dict(name=f['key'],error=str(e)[:250]))
    return dict(doi=v.get('doi'),title=v['metadata']['title'],files=a)
def dryad(d,doi):
    root='https://datadryad.org';q=root+'/api/v2/datasets/'+urllib.parse.quote(doi,safe='')
    v=json.loads(get(q));(d/'metadata.json').write_text(json.dumps(v,indent=2))
    a=[];ver=v['_links']['stash:version']['href'];w=json.loads(get(root+ver+'/files'))
    (d/'files.json').write_text(json.dumps(w,indent=2))
    for f in w['_embedded']['stash:files']:
        if f.get('size',0)>100_000_000:continue
        name=f['path']
        try:
            b=get(root+f['_links']['stash:download']['href']);assert len(b)==f['size'];a.append(save(d,name,b))
        except Exception as e:a.append(dict(name=name,error=str(e)[:250]))
    return dict(doi=doi,files=a)
def nhm(d):
    a=[];r='NaturalHistoryMuseum/plant-traits';base='https://api.github.com/repos/'+r
    c=json.loads(get(base+'/commits/main'))['sha'];v=json.loads(get(base+'/git/trees/'+c+'?recursive=1'))
    (d/'tree.json').write_text(json.dumps(v,indent=2))
    for f in v['tree']:
        path=f['path'];name=path.lower()
        if not path.startswith('output/raw/ocr-traits/') or not name.endswith(('.csv','.csv.gz','.tsv','.zip')) or f.get('size',0)>100_000_000:continue
        try:
            b=get('https://raw.githubusercontent.com/'+r+'/'+c+'/'+urllib.parse.quote(path));assert len(b)==f['size'];a.append(save(d,path,b))
        except Exception as e:a.append(dict(name=path,error=str(e)[:250]))
    return dict(commit=c,files=a)
def ckan(d):
    v=json.loads(get('https://data.nhm.ac.uk/api/3/action/package_show?id=9d05fda3-e22c-4919-bc29-76dd09cfa903'))['result'];(d/'metadata.json').write_text(json.dumps(v,indent=2));a=[]
    for f in v['resources']:
        if f['id']!='2552d157-9519-476c-995d-906e2433cc19':continue
        try:a.append(save(d,'combined.csv',get(f['url'])))
        except Exception as e:a.append(dict(name=f.get('name'),error=str(e)[:250]))
    return dict(files=a)
S={'nhm_github':(nhm,()),'nhm_portal':(ckan,()),'flores':(zenodo,('7084355',)),'rewards':(zenodo,('17157828',)),'tenerife':(zenodo,('5008210',)),'canary_flower':(dryad,('doi:10.5061/dryad.wdbrv15r1',)),'moth_traits':(dryad,('doi:10.5061/dryad.gxd2547xh',))}
def job(kv):
    k,(fn,args)=kv;d=P/k;d.mkdir(exist_ok=True)
    try:r=fn(d,*args)
    except Exception as e:r=dict(files=[],error=str(e)[:350])
    print(k,r.get('error'),[(f.get('name'),f.get('bytes'),f.get('error')) for f in r['files']],flush=True);return k,r
with concurrent.futures.ThreadPoolExecutor(max_workers=7) as e:r=dict(e.map(job,S.items()))
(P/'receipt.json').write_text(json.dumps(r,indent=2));assert any('sha256' in f for x in r.values() for f in x['files'])
