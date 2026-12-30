"""Public OSF retrieval of Carruthers et al. 2026 dated euphyllophyte tree.
Discover author-published files, do not download all 1000 bootstraps.
Only accept dated full tree with >=120k tips; preserve listing and hash.
"""
import argparse,gzip,hashlib,io,json,pathlib,re,tarfile,zipfile
import requests
from Bio import Phylo
ROOT='https://api.osf.io/v2/nodes/9tbha/files/'
def read(url):
    r=requests.get(url,timeout=(25,120));r.raise_for_status();return r.json()
def listing(url):
    while url:
        d=read(url)
        yield from d['data'];url=d.get('links',{}).get('next')
def fetch(out):
    p=pathlib.Path(out);p.mkdir(parents=True,exist_ok=True)
    receipt={'doi':'10.17605/OSF.IO/9TBHA','paper_doi':'10.1002/aps3.70092','files':[],'selected':[],'status':'not_acquired'}
    try:
        todo=[('',ROOT)];files=[]
        while todo:
            path,url=todo.pop()
            for x in listing(url):
                a=x.get('attributes',{});n=a.get('name','');full=path+'/'+n
                if a.get('kind')=='folder' or x.get('type')=='fileproviders':
                    links=x.get('relationships',{}).get('files',{}).get('links',{}).get('related',{})
                    href=links.get('href') if isinstance(links,dict) else links
                    # Do not crawl 1000 bootstrap folders; inspect their direct parent names.
                    if href and not re.search('bootstrap|bootstraps|replicates',full,re.I):todo.append((full,href))
                elif a.get('kind')=='file':
                    f={'path':full,'size':a.get('size'),'id':x.get('id'),'download':x.get('links',{}).get('download'),'hashes':a.get('extra',{}).get('hashes',{})};files.append(f)
        receipt['files']=files
        ranked=[]
        for f in files:
            x=f['path'].lower();n=x.rsplit('/',1)[-1]
            if not f['download'] or 'wcvp' in x or 'undated' in x or re.search(r'bootstr|replicat',x):continue
            if not re.search(r'\.(tre|tree|nwk|newick|nex|nexus|txt|gz|zip|tar)(?:_dated)?$',n):continue
            if not re.search(r'dat(ed|ing)|time|chronogram|consensus|mcc|best',x):continue
            sc=10*int('dated' in x)+8*int(any(k in x for k in ['consensus','mcc','best','maximum']))+3*int('euphyll' in x)
            if f['size'] and f['size']>300_000_000:continue
            ranked.append((sc,f))
        for _,f in sorted(ranked,key=lambda x:(-x[0],x[1]['path']))[:8]:
            r=requests.get(f['download'],timeout=(30,180));r.raise_for_status();b=r.content
            if f['size'] is not None:assert len(b)==f['size']
            if f['hashes'].get('sha256'):assert hashlib.sha256(b).hexdigest()==f['hashes']['sha256']
            n=f['path'].rsplit('/',1)[-1];members={}
            if n.endswith('.zip'):
                with zipfile.ZipFile(io.BytesIO(b)) as z:members={x:z.read(x) for x in z.namelist() if re.search(r'\.(tre|tree|nwk|newick|nex|nexus|txt)$',x,re.I) and 'undated' not in x.lower() and 'bootstrap' not in x.lower()}
            elif n.endswith('.gz'):
                try:members[n[:-3]]=gzip.decompress(b)
                except OSError:continue
            else:members[n]=b
            for m,data in members.items():
                try:
                    txt=data.decode();fmt='nexus' if txt.lstrip().upper().startswith('#NEXUS') else 'newick';tree=Phylo.read(io.StringIO(txt),fmt)
                    tips=tree.get_terminals();n0=len(tips)
                    if n0<120000:continue
                    ds=tree.depths();dep=[ds[x] for x in tips];lengths=[x.branch_length for x in tree.find_clades() if x is not tree.root]
                    if min(dep)<=0 or max(dep)-min(dep)>.1 or any(x is None or x<0 for x in lengths):continue
                    if fmt=='nexus':
                        buf=io.StringIO();Phylo.write(tree,buf,'newick',format_branch_length='%1.10f');data=buf.getvalue().encode()
                    rec={'source':f,'archive_sha256':hashlib.sha256(b).hexdigest(),'member':m,'tips':n0,'root_tip_min':min(dep),'root_tip_max':max(dep),'zero_edges':sum(x==0 for x in lengths),'tree_sha256':hashlib.sha256(data).hexdigest()}
                    receipt['selected'].append(rec);(p/'carruthers_dated.tre').write_bytes(data);receipt['status']='acquired'
                    break
                except (ValueError,UnicodeDecodeError,IndexError):continue
            if receipt['status']=='acquired':break
    except (requests.RequestException,ValueError,KeyError,AssertionError) as e:receipt['error']=repr(e)[:400]
    (p/'carruthers_receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt['status'],len(receipt['files']),receipt.get('selected'),receipt.get('error'),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);fetch(p.parse_args().out)
