"""Retrieve a documented dated combined tree without downloading all bootstraps."""
import sys,json,hashlib,tarfile,io,zipfile,re
from pathlib import Path
import requests
OUT=Path(sys.argv[1]);AUD=Path(sys.argv[2]);audit={}
def get(url,**kw):
    r=requests.get(url,timeout=(30,120),**kw);r.raise_for_status();return r
def good(name,size):
    return size>1000000 and name.lower().endswith(('.tre','.tree','.nwk','.newick','.nex','.nexus'))
def priority(name):
    n=name.lower();return (0 if re.search(r'best|reference|maximum.likelihood|full_dated_combined',n) else 1,n)
def save(data,source,member):
    OUT.write_bytes(data);audit.update(source=source,member=member,sha256=hashlib.sha256(data).hexdigest(),bytes=len(data));AUD.write_text(json.dumps(audit,indent=2))
    print(audit,flush=True)
def zenodo():
    u='https://zenodo.org/records/20499984/files/main_best_on_species_level_trees.tar.gz?download=1'
    b=get(u).content
    if hashlib.md5(b).hexdigest()!='38d276809e0b831d7e148452fefb9753':raise ValueError('Zenodo archive MD5 mismatch')
    with tarfile.open(fileobj=io.BytesIO(b)) as t:
        members=[m for m in t.getmembers() if m.isfile() and good(m.name,m.size) and re.search(r'full.dated.combined|dated.*(best|reference)|(best|reference).*dated',m.name,re.I)]
        audit['zenodo_members']=[m.name for m in t.getmembers()][:300]
        if not members:raise ValueError('no named full dated reference tree in code archive')
        m=min(members,key=lambda m:priority(m.name));save(t.extractfile(m).read(),u,m.name)
class Remote(io.RawIOBase):
    def __init__(self,url):
        self.url=url;self.pos=0;self.transferred=0
        r=get(url,headers={'Range':'bytes=0-0','Accept-Encoding':'identity'},stream=True)
        try:
            if r.status_code!=206:raise ValueError('range not supported')
            self.size=int(r.headers['Content-Range'].split('/')[-1])
        finally:r.close()
    def seekable(self):return True
    def readable(self):return True
    def tell(self):return self.pos
    def seek(self,off,whence=0):
        self.pos=(0 if whence==0 else self.pos if whence==1 else self.size)+off;return self.pos
    def read(self,n=-1):
        if n<0:n=self.size-self.pos
        n=min(n,self.size-self.pos)
        if n<=0:return b''
        if self.transferred+n>150000000:raise ValueError('range transfer cap')
        r=get(self.url,headers={'Range':f'bytes={self.pos}-{self.pos+n-1}','Accept-Encoding':'identity'},stream=True)
        try:
            if r.status_code!=206:raise ValueError('range not supported')
            b=r.content
            if len(b)!=n or not r.headers.get('Content-Range','').startswith(f'bytes {self.pos}-{self.pos+n-1}/'):raise ValueError('range mismatch')
        finally:r.close()
        self.pos+=n;self.transferred+=n;return b
def osf():
    queue=['https://api.osf.io/v2/nodes/9tbha/files/osfstorage/?page[size]=100'];files=[]
    while queue and len(files)<2000:
        j=get(queue.pop(0)).json()
        if j.get('links',{}).get('next'):queue.append(j['links']['next'])
        for f in j['data']:
            if f['attributes']['kind']=='folder':
                queue.append(f['relationships']['files']['links']['related']['href'])
            else:files.append(f)
    audit['osf_files']=[{'name':f['attributes']['name'],'size':f['attributes'].get('size')} for f in files]
    singles=[f for f in files if good(f['attributes']['name'],f['attributes'].get('size') or 0) and 'dated' in f['attributes']['name'].lower()]
    if singles:
        f=min(singles,key=lambda f:priority(f['attributes']['name']));u=f['links']['download'];b=get(u).content
        if len(b)!=f['attributes']['size']:raise ValueError('OSF file size mismatch')
        save(b,u,f['attributes']['name']);return
    archives=[f for f in files if 'dated' in f['attributes']['name'].lower() and 'undated' not in f['attributes']['name'].lower() and f['attributes']['name'].lower().endswith('.zip')]
    if not archives:raise ValueError('no dated OSF tree archive')
    f=min(archives,key=lambda f:priority(f['attributes']['name']));u=f['links']['download']
    try:r=Remote(u)
    except Exception:
        if (f['attributes'].get('size') or 10**12)>150000000:raise
        r=io.BytesIO(get(u).content)
    with zipfile.ZipFile(r) as z:
        members=[m for m in z.infolist() if good(m.filename,m.file_size)]
        if not members:raise ValueError('no tree members')
        m=min(members,key=lambda m:priority(m.filename))
        audit['selection']='reference if named; otherwise lexicographically first dated bootstrap; selected before trait analysis'
        save(z.read(m),u,m.filename)
for fn in (zenodo,osf):
    try:fn();break
    except Exception as e:
        audit[fn.__name__+'_error']=repr(e);print(fn.__name__,repr(e),flush=True)
else:
    AUD.write_text(json.dumps(audit,indent=2));sys.exit(1)
