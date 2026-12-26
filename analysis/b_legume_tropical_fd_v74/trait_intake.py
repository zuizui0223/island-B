import urllib.request,urllib.parse,json,sys,hashlib
from pathlib import Path
p=Path(sys.argv[1]);o=p/'results';o.mkdir(parents=True,exist_ok=True)
url='https://besjournals.onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1111%2F1365-2435.12786&file=fec12786-sup-0003-AppendixS2.csv'
def get(url):
    req=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 (compatible; scientific reproducibility audit)'})
    with urllib.request.urlopen(req,timeout=25) as r:return r.read(),r.headers.get('Content-Type'),r.geturl()
report={}
for name,u in [('wiley',url),('crossref','https://api.crossref.org/works/10.1111/1365-2435.12786')]:
    try:
        b,ct,final=get(u); report[name]={'status':'received','bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'content_type':ct,'url':final}
        if name=='crossref':
            d=json.loads(b)['message'];report[name]['relation']=d.get('relation',{});report[name]['links']=d.get('link',[])
        elif b'<html' not in b[:1000].lower() and b'<!doctype' not in b[:1000].lower():
            print('SUPPLEMENT_HEADER',repr(b[:1800]),flush=True);report[name]['preview']=b[:1800].decode('utf-8',errors='replace')
    except Exception as e:report[name]={'status':'unavailable','error':str(e)}
print('TRAIT_INTAKE',json.dumps(report,ensure_ascii=False),flush=True)
(o/'TRAIT_SOURCE_INTAKE.json').write_text(json.dumps(report,indent=2,ensure_ascii=False))
