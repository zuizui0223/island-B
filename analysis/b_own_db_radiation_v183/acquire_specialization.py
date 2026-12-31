"""Fetch publicly available model characteristics only; never infer raw edges."""
import urllib.request, json, hashlib, pathlib, io, zipfile, base64, re, csv, gzip, tempfile
P=pathlib.Path('specialization');P.mkdir(exist_ok=True);r={}
def get(u):
    with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'island-B research','Accept':'*/*'}),timeout=100) as f:return f.read()
try:
    d=json.loads(get('https://zenodo.org/api/records/19118146'))
    f=d['files'][0];u=f['links'].get('content') or f['links']['self'];b=get(u)
    assert len(b)==f['size'] and hashlib.md5(b).hexdigest()==f['checksum'].split(':')[1]
    r['archive']={'doi':d['doi'],'file':f['key'],'size':len(b),'sha256':hashlib.sha256(b).hexdigest(),'md5':hashlib.md5(b).hexdigest()}
    z=zipfile.ZipFile(io.BytesIO(b));r['members']=[{'name':n.filename,'size':n.file_size} for n in z.infolist() if not n.is_dir()]
    # Retain public data tables and code/README metadata, not large figures or fitted objects.
    import pandas as pd
    for n in z.infolist():
        if n.is_dir() or n.file_size>45000000:continue
        name=n.filename;lower=name.lower()
        if not re.search(r'\.(csv|tsv|txt|rds|rdata|rda|xlsx|r|md)$',lower):continue
        nr=z.read(name)
        if lower.endswith(('.r','.md')) and n.file_size<100000:
            # Only published scripts that describe the inputs; do not run third-party code.
            if re.search('read|data|prepar|load|import|metadata',pathlib.Path(lower).name):
                (P/(str(len(list(P.iterdir())))+'_'+pathlib.Path(name).name)).write_bytes(nr)
            continue
        try:
            if lower.endswith(('.csv','.tsv','.txt')):
                t=pd.read_csv(io.BytesIO(nr),sep=None,engine='python',nrows=2)
            elif lower.endswith('.xlsx'):t=pd.read_excel(io.BytesIO(nr),nrows=2)
            else:
                import pyreadr
                with tempfile.NamedTemporaryFile(suffix=pathlib.Path(name).suffix) as tmp:
                    tmp.write(nr);tmp.flush(); tables=pyreadr.read_r(tmp.name)
                for key,t in tables.items():
                    cols=' '.join(map(str,t.columns));r.setdefault('tables',[]).append({'name':name,'object':str(key),'shape':list(t.shape),'columns':list(map(str,t.columns))})
                    if re.search(r'lat|latitude',cols,re.I) and re.search(r'lon|long',cols,re.I):
                        fn=str(len(list(P.iterdir())))+'_spatial_metadata.csv.gz';t.to_csv(P/fn,index=False,compression='gzip')
                continue
            cols=' '.join(map(str,t.columns));r.setdefault('tables',[]).append({'name':name,'columns':list(map(str,t.columns))})
            if re.search(r'lat|latitude',cols,re.I) and re.search(r'lon|long',cols,re.I):
                fn=str(len(list(P.iterdir())))+'_'+pathlib.Path(name).name;(P/fn).write_bytes(nr)
        except Exception as e:r.setdefault('table_errors',[]).append({'name':name,'error':str(e)[:200]})
except Exception as e:r['error']=str(e)
(P/'receipt.json').write_text(json.dumps(r,indent=2))
print(json.dumps(r,indent=2))
for f in sorted(P.iterdir()):
    raw=f.read_bytes();b=io.BytesIO()
    with zipfile.ZipFile(b,'w',zipfile.ZIP_DEFLATED) as zz:zz.writestr(f.name,raw)
    blob=b.getvalue()
    print('SOURCE_MEMBER',f.name,hashlib.sha256(raw).hexdigest(),len(raw),len(blob))
    if len(blob)<=1100000:
        enc=base64.b64encode(blob).decode()
        for i in range(0,len(enc),4000):print('V183_B64',f.name.replace(' ','_'),i,enc[i:i+4000])
