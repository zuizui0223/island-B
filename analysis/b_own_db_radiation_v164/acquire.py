"""Acquire original licensed public datasets, no private DB. Retain failures explicitly."""
import concurrent.futures as cf,hashlib,json,pathlib,urllib.parse,requests,zipfile,io
OUT=pathlib.Path('v164-public')
ROOT='https://datadryad.org'
SOURCES={
 'ogasawara':('zen',19221853),
 'aride':('dryad','10.5061/dryad.44j0zpcww'),
 'wang_islands':('dryad','10.5061/dryad.t76hdr8bj'),
 'hembry':('dryad','10.5061/dryad.1224pr2'),
 'hawaii_aslan':('dryad','10.5061/dryad.tm575v4'),
 'magnolia':('fig',31856383),
 'lotus':('fig',25559724),
 'psychotria':('direct','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8590391/supplementaryFiles'),
 'razanajatovo':('dryad','10.5061/dryad.89pd54f'),
 'hawaii_table':('direct','https://research.fs.usda.gov/download/treesearch/58315.pdf'),
 'emln':('github','e66e8702910728358e71f7814d01afd3c7b00c30'),
}
def get(url):
    r=requests.get(url,timeout=(20,80),headers={'User-Agent':'island-B public source acquisition v164'});r.raise_for_status();return r
def dl(url, size=None, checksum=None):
    x=get(url).content
    if size is not None:assert len(x)==int(size)
    if checksum:
        alg,h=checksum.split(':');assert hashlib.new(alg,x).hexdigest()==h
    return x
def acquire(n,spec):
    kind,i=spec;dest=OUT/n;dest.mkdir(parents=True,exist_ok=True)
    rec={'source':n,'kind':kind,'identifier':i,'status':'not_acquired','files':[],'failures':[]}
    try:
        vals=[]
        if kind=='zen':
            j=get(f'https://zenodo.org/api/records/{i}').json();assert int(j['id'])==i;rec['doi']=j['doi']
            vals=[(x['key'],x['links'].get('content') or x['links']['self'],x['size'],x['checksum']) for x in j['files']]
        elif kind=='fig':
            j=get(f'https://api.figshare.com/v2/articles/{i}').json();assert int(j['id'])==i;rec['doi']=j['doi'];rec['version']=j['version']
            vals=[(x['name'],x.get('downloadUrl') or x.get('download_url') or f'https://api.figshare.com/v2/file/download/{x["id"]}',x['size'],'md5:'+x['computed_md5'] if x.get('computed_md5') else None) for x in j['files']]
        elif kind=='dryad':
            j=get(ROOT+'/api/v2/datasets/'+urllib.parse.quote('doi:'+i,safe='')).json();rec['doi']=i
            u=j['_links']['stash:version']['href'];rec['version']=u
            j=get(urllib.parse.urljoin(ROOT,u)).json();f=get(urllib.parse.urljoin(ROOT,j['_links']['stash:files']['href'])).json()
            vals=[(x['path'],urllib.parse.urljoin(ROOT,x['_links']['stash:download']['href']),x.get('size'),('sha256:'+x['digest']) if x.get('digestType')=='sha-256' and x.get('digest') else None) for x in f['_embedded']['stash:files']]
        elif kind=='direct':
            vals=[('supplement.zip' if n=='psychotria' else 'source.pdf',i,None,None)]
        elif kind=='github':
            api='https://api.github.com/repos/Ecological-Complexity-Lab/emln/git/trees/'+i+'?recursive=1'
            j=get(api).json();assert not j['truncated']
            vals=[(pathlib.Path(x['path']).name,'https://raw.githubusercontent.com/Ecological-Complexity-Lab/emln/'+i+'/'+urllib.parse.quote(x['path']),x['size'],None) for x in j['tree'] if x['type']=='blob' and x['path'].startswith('data/') and x['path'].lower().endswith('.rda') and x.get('size',0)<8_000_000]
            rec['listed_rda']=len(vals)
        rec['listed_files']=[{'name':x[0],'bytes':x[2]} for x in vals]
        def one(x):
            name,url,size,hash0=x
            if size and int(size)>30_000_000:return None
            if pathlib.Path(name).suffix.lower() not in ('.csv','.tsv','.txt','.xlsx','.xls','.zip','.rda','.rdata','.rds','.pdf','.md','.r','.docx'):return None
            try:
                b=dl(url,size,hash0)
                # Downloads must not be HTML error pages.
                assert not b.lstrip()[:40].lower().startswith((b'<!doctype html',b'<html'))
                if name.lower().endswith(('.zip','.xlsx','.docx')):assert zipfile.is_zipfile(io.BytesIO(b))
                if name.lower().endswith('.pdf'):assert b.startswith(b'%PDF')
                path=dest/pathlib.Path(name).name;path.write_bytes(b)
                return {'name':path.name,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'url':url}
            except Exception as e:return {'name':name,'error':repr(e)[:250]}
        with cf.ThreadPoolExecutor(max_workers=5 if kind=='github' else 3) as ex:
            for r in ex.map(one,vals):
                if r is None:continue
                if 'error' in r:rec['failures'].append(r)
                else:rec['files'].append(r)
        rec['status']='acquired' if rec['files'] else 'not_acquired'
    except Exception as e:rec['failures'].append({'error':repr(e)[:450]})
    return rec
def main():
    OUT.mkdir(exist_ok=True)
    with cf.ThreadPoolExecutor(max_workers=6) as ex:
        rr=list(ex.map(lambda x:acquire(*x),SOURCES.items()))
    (OUT/'receipt.json').write_text(json.dumps(rr,indent=2));print(json.dumps([{k:r[k] for k in ['source','status','failures']}|{'files':len(r['files'])} for r in rr],indent=2))
    assert any(r['status']=='acquired' for r in rr)
if __name__=='__main__':main()
