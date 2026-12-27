"""Only public source acquisition and file/schema audit; no co-occurrence outcomes."""
import hashlib, io, json, pathlib, re, sys, zipfile
import pandas as pd
import requests
ROOT=pathlib.Path(sys.argv[1]);ROOT.mkdir(parents=True,exist_ok=True)
S=requests.Session();S.headers['User-Agent']='Island-B research reproducibility audit/1.0'
manifest=[]
def sha256(b):return hashlib.sha256(b).hexdigest()
def get(url,**kw):
    r=S.get(url,timeout=(20,120),**kw);r.raise_for_status();return r
def safe(s):return re.sub(r'[^A-Za-z0-9._-]','_',s)
def schema(name,b,depth=0):
    ext=pathlib.Path(name).suffix.lower()
    try:
        if ext in ('.csv','.tsv','.txt'):
            # Show only delimiter/header and table dimensions, not association results.
            if ext=='.txt':
                text=b.decode('utf-8-sig',errors='replace')
                return {'text_lines':len(text.splitlines()),'first_lines':text.splitlines()[:5]}
            d=pd.read_csv(io.BytesIO(b),sep='\t' if ext=='.tsv' else None,engine='python',encoding_errors='replace')
            return {'rows':len(d),'columns':list(map(str,d.columns)),'dtypes':{str(k):str(v) for k,v in d.dtypes.items()},'sample_schema_rows':d.head(2).fillna('').astype(str).to_dict('records')}
        if ext in ('.xlsx','.xls'):
            f=pd.ExcelFile(io.BytesIO(b));res={}
            for sheet in f.sheet_names:
                d=pd.read_excel(f,sheet_name=sheet)
                res[sheet]={'rows':len(d),'columns':list(map(str,d.columns)),'sample_schema_rows':d.head(2).fillna('').astype(str).to_dict('records')}
            return res
        if ext=='.zip' and depth<2:
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                return {x.filename:schema(x.filename,z.read(x),depth+1) for x in z.infolist() if not x.is_dir() and x.file_size<100_000_000}
        return {'type':ext,'size':len(b)}
    except Exception as e:return {'schema_error':str(e)}
def save(source,fid,name,url,b,meta):
    folder=ROOT/source;folder.mkdir(exist_ok=True);target=folder/(str(fid)+'_'+safe(name));target.write_bytes(b)
    q=dict(source=source,file_id=fid,name=name,url=url,bytes=len(b),sha256=sha256(b),metadata=meta,schema=schema(name,b))
    manifest.append(q);print('V110_FILE',json.dumps(q,default=str,ensure_ascii=False)[:16000],flush=True)
def figshare():
    j=get('https://api.figshare.com/v2/articles/24002277/versions/2').json()
    (ROOT/'figshare_metadata.json').write_text(json.dumps(j,indent=2))
    assert str(j['doi'])=='10.17608/k6.auckland.24002277.v2' and j['files'], 'metadata does not identify cited source'
    print('V110_SOURCE',json.dumps({k:j.get(k) for k in ['id','title','doi','version','license','published_date']},ensure_ascii=False),flush=True)
    for f in j['files']:
        b=get(f['download_url']).content
        assert len(b)==f['size'],f['name']
        md5=f.get('computed_md5') or f.get('supplied_md5')
        if md5:assert hashlib.md5(b).hexdigest()==md5, f['name']
        save('atoll_figshare',f['id'],f['name'],f['download_url'],b,{'doi':j['doi'],'version':j.get('version'),'license':j.get('license')})
def dryad():
    # Dryad's public API; do not attempt to bypass a login or permission wall.
    u='https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.m86s6'
    j=get(u).json();(ROOT/'dryad_metadata.json').write_text(json.dumps(j,indent=2))
    print('V110_SOURCE',json.dumps({k:j.get(k) for k in ['identifier','title','publicationDate','versionNumber','license']},ensure_ascii=False),flush=True)
    v=j.get('_links',{}).get('stash:version',{}).get('href')
    assert v,'no version link'
    from urllib.parse import urljoin
    x=get(urljoin(u,v)).json();(ROOT/'dryad_version.json').write_text(json.dumps(x,indent=2))
    files=x.get('_links',{}).get('stash:files',{}).get('href')
    assert files,'no version file list'
    q=get(urljoin(u,files)).json();(ROOT/'dryad_files.json').write_text(json.dumps(q,indent=2))
    for f in q.get('_embedded',{}).get('stash:files',[]):
        name=f.get('path') or f.get('name'); down=f.get('_links',{}).get('stash:download',{}).get('href')
        if not (name and down):continue
        b=get(urljoin(u,down)).content
        if isinstance(f.get('size'),int):assert len(b)==f['size']
        save('inoculation_dryad',f.get('id','file'),name,urljoin(u,down),b,{'doi':'10.5061/dryad.m86s6'})
def main():
    audit={}
    for name,fn in [('atoll_figshare',figshare),('inoculation_dryad',dryad)]:
        try:fn();audit[name]={'status':'retrieved' if any(x['source']==name for x in manifest) else 'no_files'}
        except Exception as e:audit[name]={'status':'blocked','error':str(e)[:500]}
    (ROOT/'SOURCE_MANIFEST.json').write_text(json.dumps(manifest,indent=2,default=str,ensure_ascii=False))
    (ROOT/'AUDIT.json').write_text(json.dumps(audit,indent=2))
    print('V110_AUDIT',json.dumps(audit),flush=True)
    if not manifest:raise SystemExit('No public source data retrieved')
if __name__=='__main__':main()
