"""Collect publicly available original network archives and provenance.
No owner database or private coordinates sent to source providers."""
import argparse,hashlib,json,pathlib,time,urllib.parse
import requests
REPO='Ecological-Complexity-Lab/spatial_modularity_in_the_canary_islands'
DOIS=['10.5061/dryad.76173','10.5061/dryad.t76hdr8bj','10.5061/dryad.44j0zpcww','10.5061/dryad.tm575v4','10.5061/dryad.k3j9kd5pf']
def main(out):
    out.mkdir(parents=True,exist_ok=True)
    s=requests.Session();s.headers['User-Agent']='IslandB-open-data-research/1.0'
    audit=[]
    def get(url,**kwargs):
        time.sleep(1.2);r=s.get(url,timeout=(15,100),**kwargs);r.raise_for_status();return r
    def save(url,filename):
        if not url.startswith('https://'):raise ValueError('https required')
        f=out/filename;h=hashlib.sha256();n=0
        try:
            with get(url,stream=True) as r, f.open('wb') as w:
                for b in r.iter_content(chunk_size=1024*1024):
                    n+=len(b)
                    if n>150_000_000:raise ValueError('file size cap')
                    h.update(b);w.write(b)
            return dict(url=url,file=filename,bytes=n,sha256=h.hexdigest())
        except Exception:
            f.unlink(missing_ok=True);raise
    try:
        base='https://api.github.com/repos/'+REPO
        meta=get(base).json();head=get(base+'/commits/'+urllib.parse.quote(meta['default_branch'],safe='')).json()['sha']
        tree=get(base+'/git/trees/'+head,params={'recursive':'1'}).json()
        paths=[x for x in tree['tree'] if x['type']=='blob' and x['size']<=50_000_000 and x['path'].lower().endswith(('.csv','.tsv','.txt','.xlsx','.md','.json')) and any(k in x['path'].lower() for k in ('interaction','network','species','layer','node','readme','pollinat','taxon','site'))]
        print('Canary',head,len(paths),flush=True)
        rec=dict(source=REPO,commit=head,tree_truncated=tree.get('truncated'),paths=[x['path'] for x in paths],files=[])
        for i,x in enumerate(paths[:40]):
            try:rec['files'].append(save('https://raw.githubusercontent.com/'+REPO+'/'+head+'/'+urllib.parse.quote(x['path']),f'canary_{i:02d}_'+pathlib.Path(x['path']).name))
            except Exception as e:rec['files'].append(dict(path=x['path'],error=str(e)))
        audit.append(rec)
    except Exception as e:audit.append(dict(source=REPO,error=str(e)))
    for i,doi in enumerate(DOIS):
        rec=dict(source=doi,files=[])
        try:
            url='https://datadryad.org/api/v2/datasets/'+urllib.parse.quote('doi:'+doi,safe='')
            d=get(url).json();rec['title']=d.get('title');rec['metadata']=d.get('_links',{})
            link=d['_links']['stash:version']['href']
            vs=get(urllib.parse.urljoin('https://datadryad.org',link)).json()
            link=vs['_links']['stash:files']['href']
            file_url=urllib.parse.urljoin('https://datadryad.org',link)
            v=get(file_url,params={'per_page':100}).json()
            for j,f in enumerate(v.get('_embedded',{}).get('stash:files',[])):
                path=f.get('path',''); rec['files'].append(dict(path=path,size=f.get('size')))
                if not path.lower().endswith(('.csv','.tsv','.txt','.xlsx','.xls','.zip','.rdata','.rds')) or f.get('size',0)>150_000_000:continue
                dl=f.get('_links',{}).get('stash:download',{}).get('href')
                if not dl:continue
                try:rec['files'][-1].update(save(urllib.parse.urljoin('https://datadryad.org',dl),f'dryad_{i}_{j}_'+pathlib.Path(path).name))
                except Exception as e:rec['files'][-1]['error']=str(e)
        except Exception as e:rec['error']=str(e)
        audit.append(rec);print(doi,rec.get('title'),len(rec['files']),rec.get('error'),flush=True)
    (out/'receipt.json').write_text(json.dumps(audit,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);main(p.parse_args().out)
