import hashlib, io, json, pathlib, sys, urllib.request, zipfile, tarfile, xml.etree.ElementTree as ET
import pandas as pd

out=pathlib.Path(sys.argv[1]); out.mkdir(parents=True,exist_ok=True)
root='41467_2024_51556_MOESM'; items={'checklists':4,'islands':6,'radiations':7}
manifest={}
def get(u,limit=120_000_000):
    req=urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0 (academic reproducibility; island-B)'})
    with urllib.request.urlopen(req,timeout=90) as r: b=r.read(limit+1); final=r.url
    if len(b)>limit:raise ValueError('size limit exceeded')
    return b,final
def workbook(label,b,u,final,attempts):
    if not zipfile.is_zipfile(io.BytesIO(b)):raise ValueError('not a ZIP workbook')
    with pd.ExcelFile(io.BytesIO(b),engine='openpyxl') as wb:
        sheets={n:[str(c) for c in pd.read_excel(wb,sheet_name=n,nrows=0).columns] for n in wb.sheet_names}
    (out/f'{label}.xlsx').write_bytes(b)
    manifest[label]={'url':u,'final_url':final,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'sheets':sheets,'attempts':attempts}
def save():
    (out/'source_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False))
for label,num in items.items():
    name=f'{root}{num}_ESM.xlsx'
    urls=[f'https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41467-024-51556-7/MediaObjects/{name}',f'https://pmc.ncbi.nlm.nih.gov/articles/instance/11343744/bin/{name}']
    attempts=[]
    for u in urls:
        try:
            b,final=get(u);workbook(label,b,u,final,attempts);break
        except Exception as e:attempts.append({'url':u,'error':str(e)})
    else:manifest[label]={'attempts':attempts,'status':'unavailable'}
    save()
# Official Europe PMC OA bundle for the same paper, matched by the exact cited file basename.
bundle='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11343744/supplementaryFiles?includeInlineImage=false'
missing=lambda:[k for k in items if not (out/f'{k}.xlsx').exists()]
def recover(members,read,u,final):
    for k in missing():
        name=f'{root}{items[k]}_ESM.xlsx'
        hit=[n for n in members if pathlib.PurePosixPath(n).name==name]
        if len(hit)==1:
            workbook(k,read(hit[0]),u,final,manifest[k].get('attempts',[]))
if missing():
    try:
        b,final=get(bundle)
        with zipfile.ZipFile(io.BytesIO(b)) as z: recover(z.namelist(),z.read,bundle,final)
        manifest['europe_pmc_bundle']={'url':bundle,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
    except Exception as e:manifest['europe_pmc_bundle']={'url':bundle,'error':str(e)}
    save()
# NCBI OA archive is an equivalent official source. Require exact file names; do not infer data.
if missing():
    oa='https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC11343744'
    try:
        b,_=get(oa,1_000_000);links=[e.attrib['href'] for e in ET.fromstring(b).iter('link') if e.get('format')=='tgz']
        if len(links)!=1:raise ValueError(f'expected one OA package; got {len(links)}')
        u=links[0].replace('ftp://ftp.ncbi.nlm.nih.gov/','https://ftp.ncbi.nlm.nih.gov/')
        if not u.startswith('https://ftp.ncbi.nlm.nih.gov/'):raise ValueError('unexpected OA archive host')
        b,final=get(u)
        with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as t:
            recover([m.name for m in t.getmembers() if m.isfile() and m.size<100_000_000],lambda n:t.extractfile(n).read(),u,final)
        manifest['ncbi_oa_bundle']={'url':u,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
    except Exception as e:manifest['ncbi_oa_bundle']={'url':oa,'error':str(e)}
    save()
# The independent wood-transition dataset: verify the author archive exactly against Zenodo metadata.
try:
    u='https://zenodo.org/api/records/6325640';b,_=get(u,4_000_000);d=json.loads(b)
    files=[{'key':x.get('key'),'size':x.get('size'),'checksum':x.get('checksum')} for x in d.get('files',[])]
    rec={'url':u,'doi':d.get('doi'),'files':files};manifest['wood_transition_source']=rec;save()
    f=next(x for x in files if x['key']=='input.zip')
    u='https://zenodo.org/records/6325640/files/input.zip?download=1'
    b,final=get(u,80_000_000)
    if len(b)!=f['size'] or 'md5:'+hashlib.md5(b).hexdigest()!=f['checksum']:raise ValueError('Zenodo input archive checksum/size mismatch')
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        rec.update({'archive_url':u,'archive_bytes':len(b),'archive_sha256':hashlib.sha256(b).hexdigest(),'archive_entries':[{'path':i.filename,'bytes':i.file_size} for i in z.infolist() if not i.is_dir()]})
        # Index schema for modest tabular files, without publishing underlying full data here.
        inventory={}
        for i in z.infolist():
            n=i.filename
            if i.is_dir() or i.file_size>20_000_000 or not n.lower().endswith(('.csv','.xlsx','.tsv')):continue
            try:
                raw=z.read(i)
                if n.lower().endswith('.xlsx'):
                    with pd.ExcelFile(io.BytesIO(raw)) as w: inventory[n]={s:[str(c) for c in pd.read_excel(w,sheet_name=s,nrows=0).columns] for s in w.sheet_names}
                else:inventory[n]=[str(c) for c in pd.read_csv(io.BytesIO(raw),sep='\t' if n.lower().endswith('.tsv') else None,engine='python',nrows=0).columns]
            except Exception as e:inventory[n]={'error':str(e)}
        rec['table_schema']=inventory
except Exception as e:manifest.setdefault('wood_transition_source',{})['archive_error']=str(e)
save()
print(json.dumps({k:('acquired' if (out/f'{k}.xlsx').exists() else 'unavailable') for k in items},indent=2))
print('wood input archive verified:', 'archive_sha256' in manifest.get('wood_transition_source',{}))
if missing():raise SystemExit('Required original workbooks unavailable; read source_manifest.json')
