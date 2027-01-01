"""Retrieve versioned, openly downloadable island visitation source files.
No owner data is sent. Dryad metadata only when download requires a login.
Keep all source status and checksums, including failed requests."""
import concurrent.futures as cf,hashlib,io,json,pathlib,time,zipfile
import requests
from openpyxl import load_workbook
OUT=pathlib.Path('b_v196_sources');OUT.mkdir(exist_ok=True)
def fetch(url,timeout=50):
    r=requests.get(url,timeout=(15,timeout),headers={'User-Agent':'IslandB publicly available research data retrieval'});r.raise_for_status();return r.content
def save(d,name,blob,expected=None):
    if expected:
        a,b=expected.split(':',1);assert hashlib.new(a,blob).hexdigest()==b
    if not blob:raise ValueError('empty')
    f=d/pathlib.Path(name).name;f.write_bytes(blob)
    x={'file':f.name,'bytes':len(blob),'sha256':hashlib.sha256(blob).hexdigest()}
    if zipfile.is_zipfile(f):
        with zipfile.ZipFile(f) as z:x['members']=[dict(name=i.filename,bytes=i.file_size) for i in z.infolist()]
    if f.suffix.lower()=='.xlsx':
        w=load_workbook(f,read_only=True,data_only=True)
        x['sheets']=[dict(name=s.title,rows=s.max_row,cols=s.max_column,first_rows=[list(map(str,r)) for r in list(s.iter_rows(min_row=1,max_row=min(3,s.max_row),values_only=True))]) for s in w]
    return x
def job(spec):
    k,kind,val=spec;d=OUT/k;d.mkdir(exist_ok=True);r={'kind':kind,'source':val,'files':[]}
    try:
        if kind=='zenodo':
            raw=fetch('https://zenodo.org/api/records/'+val)
            x=json.loads(raw);(d/'metadata.json').write_bytes(raw);r['title']=x['metadata']['title'];r['doi']=x.get('doi')
            for f in x.get('files',[]):
                if f.get('size',0)>40_000_000:continue
                try:r['files'].append(save(d,f['key'],fetch(f['links']['self']),f['checksum']))
                except Exception as e:r['files'].append({'file':f['key'],'error':str(e)[:220]})
        elif kind=='epmc':
            base='https://www.ebi.ac.uk/europepmc/webservices/rest/'
            if val.startswith('10.'):
                import urllib.parse
                x=json.loads(fetch(base+'search?format=json&query='+urllib.parse.quote('DOI:'+val)))
                matches=[q['pmcid'] for q in x.get('resultList',{}).get('result',[]) if q.get('doi','').lower()==val.lower() and 'pmcid' in q]
                assert len(set(matches))==1, 'no unique PMC ID'
                val=matches[0];r['pmcid']=val
            base+=val
            for name,endpoint in [('fullTextXML.xml','fullTextXML'),('supplementaryFiles.zip','supplementaryFiles')]:
                try:
                    raw=fetch(base+'/'+endpoint)
                    if endpoint=='supplementaryFiles' and not zipfile.is_zipfile(io.BytesIO(raw)):raise ValueError('not zip')
                    if endpoint=='fullTextXML' and not raw.lstrip().startswith(b'<?xml'):raise ValueError('not XML')
                    r['files'].append(save(d,name,raw))
                except Exception as e:r['files'].append({'file':name,'error':str(e)[:220]})
        elif kind=='pdf':
            raw=fetch(val)
            assert raw[:4]==b'%PDF'
            r['files'].append(save(d,'article.pdf',raw))
        elif kind=='dryad_metadata':
            import urllib.parse
            x=json.loads(fetch('https://datadryad.org/api/v2/datasets/'+urllib.parse.quote('doi:'+val,safe='')))
            (d/'metadata.json').write_text(json.dumps(x,indent=2));r['title']=x.get('title');r['access']='download requires authentication on landing page; metadata only'
        r['status']='acquired' if any('sha256' in f for f in r['files']) else 'metadata_only_or_failed'
    except Exception as e:r['status']='failed';r['error']=str(e)[:220]
    print(k,r['status'],[(f['file'],f.get('bytes'),f.get('error')) for f in r['files']],flush=True)
    return k,r
specs=[
 ('Ogasawara2026','zenodo','19221853'),
 ('Galapagos2012_review','epmc','PMC3489146'),
 ('Galapagos2013','epmc','PMC3619457'),
 ('Galapagos2015_bird','epmc','10.1038/ncomms7376'),
 ('Galapagos2015_spatiotemporal','epmc','PMC4522039'),
 ('Hawaii2022_pollen','pdf','https://research.fs.usda.gov/download/treesearch/65277.pdf'),
 ('Hawaii2026_lobelioids','epmc','PMC13446026'),
 ('Hawaii2026_case','dryad_metadata','10.5061/dryad.sj3tx96kr'),
 ('Hawaii2019_aslan','dryad_metadata','10.5061/dryad.tm575v4'),
 ('Hawaii2022_liang','zenodo','5387372'),
 ('Sardinia2026','epmc','PMC13053173')]
with cf.ThreadPoolExecutor(max_workers=5) as ex:
    receipt=dict(ex.map(job,specs))
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2))
assert any(x['status']=='acquired' for x in receipt.values())
