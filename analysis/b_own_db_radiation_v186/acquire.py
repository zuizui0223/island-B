"""Fetch published primary-data archive, verify supplied checksums; never execute external scripts."""
import urllib.request,json,hashlib,pathlib,zipfile,io,base64,re
P=pathlib.Path('v186_public');P.mkdir(exist_ok=True)
def get(u):
    with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'island-B research','Accept':'*/*'}),timeout=90) as f:return f.read()
def save(name,b):
    n=pathlib.Path(name).name
    (P/n).write_bytes(b)
    return {'name':n,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
r={}
try:
    a=json.loads(get('https://api.figshare.com/v2/projects/120921/articles?page_size=100'))
    r['figshare_articles']=[]
    for art in a:
        d=json.loads(get('https://api.figshare.com/v2/articles/'+str(art['id'])))
        rr={k:d.get(k) for k in ['id','title','doi','url_public_html','license','description']};rr['files']=[]
        for f in d.get('files',[]):
            if f.get('size',0)>25000000 or not re.search(r'\.(csv|tsv|txt|xlsx?|zip|rds|rdata|rda|md|r)$',f['name'],re.I):continue
            b=get(f['downloadUrl'] if 'downloadUrl' in f else f['download_url'])
            assert len(b)==f['size']
            md=f.get('computed_md5') or f.get('supplied_md5')
            if md:assert hashlib.md5(b).hexdigest()==md
            rr['files'].append(save(str(art['id'])+'_'+f['name'],b))
        r['figshare_articles'].append(rr)
except Exception as e:r['figshare_error']=repr(e)
try:
    from bs4 import BeautifulSoup
    from urllib.parse import urljoin
    u='https://www.ecologia.ib.usp.br/iwdb/html/kaiser-bunbury_et_al_2017.html'
    h=BeautifulSoup(get(u),'html.parser')
    links=[urljoin(u,a['href']) for a in h.select('a[href]') if re.search(r'\.(xlsx?|csv|zip|txt)(\?|$)',a['href'],re.I)]
    r['seychelles_links']=links;r['seychelles_files']=[]
    for l in links:
        b=get(l)
        if len(b)<=30000000:r['seychelles_files'].append(save('seychelles_'+l.split('/')[-1].split('?')[0],b))
except Exception as e:r['seychelles_error']=repr(e)
(P/'receipt.json').write_text(json.dumps(r,indent=2))
print(json.dumps(r,indent=2))
for f in sorted(P.iterdir()):
    b=io.BytesIO();raw=f.read_bytes()
    with zipfile.ZipFile(b,'w',zipfile.ZIP_DEFLATED) as z:z.writestr(f.name,raw)
    print('MEMBER',f.name,len(raw),hashlib.sha256(raw).hexdigest(),len(b.getvalue()))
    if len(b.getvalue())<=700000:
        s=base64.b64encode(b.getvalue()).decode()
        for i in range(0,len(s),4000):print('V186_B64',f.name.replace(' ','_'),i,s[i:i+4000])
assert any(a['files'] for a in r.get('figshare_articles',[])) or r.get('seychelles_files'), 'no source file obtained'
