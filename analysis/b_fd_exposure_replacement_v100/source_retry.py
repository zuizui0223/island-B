"""Bounded public-source recovery; original FD SHA and blob checks stay authoritative."""
import hashlib, io, json, time, urllib.request
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlsplit

PREFIX='https://raw.githubusercontent.com/joseblanuza/EuPPollNet/v1.3.0/Data/3_Final_data/'
FILES={'Interaction_data.csv.gz':('cde17692dc66946002e19026433d9db429357d28873a369d884941f71131db61','6e639d4af81feee76eefa6804622f8b901c39feb'),
       'Metadata.csv':(None,'f9708e2f2b142ab2437a8be9d16e33aaefdef0ed')}
def verified_local(p, pins):
    if p.stat().st_size>5_000_000:return False
    data=p.read_bytes();sha,blob=pins
    return (not sha or hashlib.sha256(data).hexdigest()==sha) and hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==blob
TRANSIENT={408,429,500,502,503,504}
def install(local, receipt, opener=None, sleep=time.sleep, delays=(2,7,20,45)):
    """Keep exact local pinned sources and retry transient HTTP/transport failures.
    No bypass of checksum failures, permission errors or missing source identity.
    """
    local=Path(local) if local else None
    receipt=Path(receipt);receipt.parent.mkdir(parents=True,exist_ok=True)
    events=[]
    raw=opener or urllib.request.urlopen
    def record(url,method,status):
        events.append(dict(url=url,method=method,status=status))
        receipt.write_text(json.dumps(events,indent=2))
    def wrapped(req,*args,**kwargs):
        url=req.full_url if isinstance(req,urllib.request.Request) else str(req)
        # Exact names only; FD's original download() independently checks both pins.
        if local and url.startswith(PREFIX) and url[len(PREFIX):] in FILES:
            p=local/'Data'/'3_Final_data'/url[len(PREFIX):]
            if p.is_file():
                if verified_local(p,FILES[url[len(PREFIX):]]):
                    record(url,'local_tag_checkout','verified_opened')
                    return p.open('rb')
                record(url,'local_tag_checkout','pin_mismatch_not_used')
        alternatives=[(url,req)]
        u=urlsplit(url)
        if u.scheme=='https' and u.netloc=='raw.githubusercontent.com':
            parts=u.path.lstrip('/').split('/',3)
            if len(parts)==4 and not u.query:
                o,r,ref,path=parts
                alt=f'https://github.com/{o}/{r}/raw/{ref}/{path}'
                new=(urllib.request.Request(alt,headers=dict(req.header_items()),method=req.get_method())
                     if isinstance(req,urllib.request.Request) else alt)
                alternatives.append((alt,new))
        last=None
        for i,(target,item) in enumerate(alternatives):
            for attempt in range(len(delays)+1):
                try:
                    response=raw(item,*args,**kwargs)
                    record(target,'http_open','opened')
                    return response
                except HTTPError as e:
                    last=e;record(target,'http_open',e.code)
                    if e.code not in TRANSIENT:raise
                except (URLError,TimeoutError,ConnectionError) as e:
                    last=e;record(target,'http_open',type(e).__name__)
                if attempt<len(delays):sleep(delays[attempt])
        raise last
    urllib.request.urlopen=wrapped
    return wrapped,raw

def self_test():
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp);f=root/'Data'/'3_Final_data'/'Metadata.csv';f.parent.mkdir(parents=True);f.write_bytes(b'fixture')
        calls=[]
        def fake(req,*args,**kw):
            url=req.full_url if isinstance(req,urllib.request.Request) else req
            calls.append(url)
            if 'raw.githubusercontent.com' in url:raise HTTPError(url,503,'transient',None,None)
            return io.BytesIO(b'fallback')
        prior=urllib.request.urlopen;pin=FILES['Metadata.csv']
        FILES['Metadata.csv']=(None,hashlib.sha1(b'blob 7\0fixture').hexdigest())
        try:
            wrap,_=install(root,root/'receipt.json',opener=fake,sleep=lambda x:None,delays=(0,))
            assert wrap(PREFIX+'Metadata.csv').read()==b'fixture' and not calls
            assert wrap(PREFIX+'Interaction_data.csv.gz').read()==b'fallback'
            assert len(calls)==3 and 'github.com/joseblanuza/EuPPollNet/raw/v1.3.0/' in calls[-1]
            assert json.loads((root/'receipt.json').read_text())[-1]['status']=='opened'
        finally:
            urllib.request.urlopen=prior;FILES['Metadata.csv']=pin
    print('SOURCE_RETRY_TEST_PASS')
if __name__=='__main__':self_test()
