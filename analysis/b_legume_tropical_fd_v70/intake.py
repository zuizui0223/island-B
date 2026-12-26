"""Public source acquisition and schema audit; no outcome data are read."""
import hashlib, io, json, re, sys, zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
import requests
ROOT=Path(sys.argv[1]); ROOT.mkdir(parents=True,exist_ok=True)
RAW=ROOT/'raw'; RAW.mkdir(exist_ok=True)
AUD=ROOT/'audit'; AUD.mkdir(exist_ok=True)
def download(url, dest):
    try:
        r=requests.get(url,timeout=(12,40),headers={'User-Agent':'Island-B research reproducibility audit (public data)'})
        r.raise_for_status()
        if 'text/html' in r.headers.get('Content-Type','').lower():raise ValueError('HTML rather than data')
        dest.write_bytes(r.content)
        d=dict(name=dest.name,url=url,status='ok',bytes=len(r.content),sha256=hashlib.sha256(r.content).hexdigest())
    except Exception as e:d=dict(name=dest.name,url=url,status='failed',error=str(e)[:300])
    print('FETCH',json.dumps(d),flush=True)
    return d
def inspect(f):
    try:
        if f.suffix=='.xlsx':
            xl=pd.ExcelFile(f)
            return dict(name=f.name,sheets={s:list(xl.parse(s,nrows=4).columns.astype(str)) for s in xl.sheet_names})
        if f.suffix=='.csv':
            try:d=pd.read_csv(f,sep=None,engine='python',encoding='utf-8-sig',nrows=5)
            except UnicodeDecodeError:d=pd.read_csv(f,sep=None,engine='python',encoding='latin1',nrows=5)
            return dict(name=f.name,columns=list(d.columns),sample=d.head(2).fillna('').astype(str).to_dict('records'))
        if f.suffix=='.zip':
            with zipfile.ZipFile(f) as z:return dict(name=f.name,members=z.namelist()[:250],n_members=len(z.namelist()))
    except Exception as e:return dict(name=f.name,error=str(e)[:300])
    return dict(name=f.name)
def figshare():
    out=[]
    dest=RAW/'figshare.json'; out.append(download('https://api.figshare.com/v2/articles/7100525/versions/4',dest))
    if dest.exists():
        for f in json.loads(dest.read_text()).get('files',[]):
            print('FIGSHARE_FILE',f.get('name'),f.get('downloadUrl'),flush=True)
            name=Path(f['name']).name
            if 'specimen' in name.lower() or 'trait' in name.lower():
                url=f.get('downloadUrl') or f.get('download_url') or ('https://ndownloader.figshare.com/files/'+str(f['id']) if f.get('id') else None)
                if url:out.append(download(url,RAW/name))
                else:print('FIGSHARE_FILE_KEYS',list(f),flush=True)
    return out
def dryad(doi,key):
    out=[]
    f=RAW/(key+'.json')
    out.append(download('https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.'+doi,f))
    if f.exists():
        v=json.loads(f.read_text()).get('_links',{}).get('stash:version',{}).get('href')
        if v:
            vf=RAW/(key+'_version.json'); out.append(download('https://datadryad.org'+v if v.startswith('/') else v,vf))
            if vf.exists():
                links=json.loads(vf.read_text()).get('_links',{})
                l=links.get('stash:files',{}).get('href')
                if l:
                    ff=RAW/(key+'_files.json');out.append(download('https://datadryad.org'+l if l.startswith('/') else l,ff))
                    if ff.exists():
                        for entry in json.loads(ff.read_text()).get('_embedded',{}).get('stash:files',[]):
                            name=Path(entry.get('path','')).name
                            if not name or not re.search(r'\.(csv|xlsx|txt|zip)$',name,re.I):continue
                            if key=='carstensen' and 'Brazil' not in name:continue
                            link=entry.get('_links',{}).get('stash:download',{}).get('href')
                            if link:out.append(download('https://datadryad.org'+link if link.startswith('/') else link,RAW/(key+'_'+name)))
    return out
def wol():
    out=[download('https://www.web-of-life.es/api/v1/networks.csv',RAW/'wol_networks.csv')]
    if (RAW/'wol_networks.csv').exists():
        d=pd.read_csv(RAW/'wol_networks.csv')
        print('WOL_METADATA_COLUMNS',list(d.columns),flush=True)
        col={re.sub(r'[^a-z0-9]+','_',str(x).lower()).strip('_'):x for x in d.columns}
        def get(*names):return next((col[n] for n in names if n in col),None)
        lat=get('latitude','lat'); idc=get('network','network_id','network_name','id'); loc=get('country','location','locality','site'); typ=get('interaction_type','type')
        if lat and idc and loc:
            m=pd.to_numeric(d[lat],errors='coerce').abs().le(23.5)&d[loc].astype(str).str.contains('Brazil|Brasil',case=False)
            if typ:m &= d[typ].astype(str).str.contains('pollination',case=False)
            else:m &= d[idc].astype(str).str.startswith('M_PL')
            selected=d[m].copy();selected.to_csv(AUD/'WOL_SELECTED_METADATA.csv',index=False)
            print('WOL_SELECTED',len(selected),flush=True)
            print('WOL_SITES',selected[[idc,'latitude','longitude','location','country','author','doi']].to_json(orient='records'),flush=True)
            jobs=[(f'https://www.web-of-life.es/api/v1/networks/{i}/{t}.csv',RAW/f'wol_{i}_{t}.csv') for i in selected[idc].astype(str) if re.fullmatch(r'M_PL_[A-Za-z0-9_]+',i) for t in ['edges','species']]
            with ThreadPoolExecutor(max_workers=5) as ex:out+=list(ex.map(lambda x:download(*x),jobs))
    return out
def safe(f):
    try:return f()
    except Exception as e:
        print('SOURCE_SCHEMA_ERROR',f.__name__,repr(e),flush=True)
        return [dict(name=f.__name__,status='schema_error',error=str(e)[:300])]
with ThreadPoolExecutor(max_workers=5) as ex:
    groups=list(ex.map(safe,[figshare,wol,lambda:dryad('c45cd','carstensen'),lambda:dryad('c59zw3rr7','caatinga'),lambda:dryad('5g10870','seasonal')]))
records=[x for xs in groups for x in xs]
pd.DataFrame(records).to_csv(AUD/'SOURCE_MANIFEST.csv',index=False)
schema=[inspect(f) for f in sorted(RAW.iterdir()) if f.suffix in ['.csv','.xlsx','.zip'] and not ('_edges' in f.name or '_species' in f.name)]
for suf in ['_edges.csv','_species.csv']:
    f=next(iter(sorted(RAW.glob('wol_*'+suf))),None)
    if f:schema.append(inspect(f))
(AUD/'SCHEMA.json').write_text(json.dumps(schema,indent=2,ensure_ascii=False))
for row in schema:print('SCHEMA',json.dumps(row,ensure_ascii=False)[:2000],flush=True)
print('SOURCE_TOTAL',len(records),'ok',sum(x['status']=='ok' for x in records),flush=True)
