"""Best effort retrieval of the public PolLimCrop data (crop sensitivity only)."""
import hashlib, io, json, sys, zipfile
from pathlib import Path
import requests
import pandas as pd
import xml.etree.ElementTree as ET
root,out=map(Path,sys.argv[1:]); out.mkdir(parents=True,exist_ok=True)
log={'doi':'10.6084/m9.figshare.c.6640595.v1','attempts':[]}
required={'species','scale','supplement_type','fs_bag_m','fs_sup_m','article_code'}
def get(url):
    r=requests.get(url,timeout=(10,35));r.raise_for_status()
    if len(r.content)>70_000_000:raise ValueError('download too large')
    return r
def decode(b,url):
    import re, csv
    members=[]
    if zipfile.is_zipfile(io.BytesIO(b)):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            log['attempts'].append({'url':url,'archive_members':[x.filename for x in z.infolist()][:30]})
            members=[(i.filename,z.read(i)) for i in z.infolist() if i.filename.lower().endswith(('.csv','.tsv','.txt','.xlsx','.xls')) and i.file_size<30_000_000]
    else:members=[(url,b)]
    aliases={'plant_species':'species','species_name':'species','taxon_name':'species','species_scientific_name':'species','articlecode':'article_code','article':'article_code','study_code':'article_code','supplementation_type':'supplement_type','supplement_type':'supplement_type','experiment_scale':'scale','experimental_scale':'scale'}
    def norm(x):
        x.columns=[re.sub(r'[^a-z0-9]+','_',str(c).strip().lower()).strip('_') for c in x.columns]
        x.rename(columns=aliases,inplace=True)
        x.rename(columns={c:c[:-5]+'_m' for c in x.columns if c.endswith('_mean')},inplace=True)
        if len(x)!=1169 and 'line' in x:
            lines=pd.to_numeric(x.line,errors='coerce')
            good=lines.between(1,1169)
            if good.sum()==1169 and set(lines[good])==set(range(1,1170)):x=x[good].copy()
        return x
    for member,data in members:
        candidates=[]
        if member.lower().endswith(('.xlsx','.xls')):
            try:
                for name,x in pd.read_excel(io.BytesIO(data),sheet_name=None).items():candidates.append((name,x))
            except Exception:pass
        else:
            log['attempts'].append({'member':member,'byte_length':len(data),'prefix_hex':data[:24].hex(),'nul_prefix':data[:1024].count(b'\x00')})
            for encoding in ['utf-8-sig','utf-16','utf-16-le','utf-16-be','cp1252','latin1']:
                try: raw=data.decode(encoding)
                except UnicodeError:continue
                # Avoid treating UTF16 as bytewise text or vice versa.
                if '\x00' in raw[:1024]:continue
                # Some public archives export each complete CSV record as a
                # single quoted cell. Decode the outer CSV, then parse the inner
                # delimiter. Do not strip quoting inside individual fields.
                for outer in [',',';','\t']:
                    try:
                        rr=list(csv.reader(io.StringIO(raw),delimiter=outer,strict=True))
                        if len(rr)>1000 and all(len(row)==1 or not row for row in rr):
                            inner='\n'.join(row[0] for row in rr if row)
                            for sep2 in [';',',','\t','|']:
                                try:
                                    y=pd.read_csv(io.StringIO(inner),sep=sep2,engine='python',dtype=str)
                                    candidates.append(('nested '+outer+'/'+sep2+'/'+encoding,y))
                                except (ValueError,UnicodeError,pd.errors.ParserError):pass
                    except csv.Error:pass
                # Sometimes delimiter splitting is blocked by a single outer
                # quote on every physical record; decode exactly one quote layer.
                lines=raw.splitlines()
                if len(lines)>1000 and all(l.startswith('"') and l.endswith('"') for l in lines if l.strip()):
                    inner='\n'.join(l[1:-1].replace('""','"') for l in lines if l.strip())
                    for sep2 in [';',',','\t','|']:
                        try:candidates.append(('unwrapped '+sep2+'/'+encoding,pd.read_csv(io.StringIO(inner),sep=sep2,engine='python',dtype=str)))
                        except (ValueError,UnicodeError,pd.errors.ParserError):pass
                # Direct normal parse also covers UTF-16 and alternate delimiters.
                for sep2 in [';',',','\t','|']:
                    try:candidates.append(('decoded '+sep2+'/'+encoding,pd.read_csv(io.StringIO(raw),sep=sep2,engine='python',dtype=str)))
                    except (ValueError,UnicodeError,pd.errors.ParserError):pass
            for encoding in ['utf-8-sig','latin1']:
                for sep in [';',',','\t',None]:
                    try:
                        x=pd.read_csv(io.BytesIO(data),sep=sep,engine='python',encoding=encoding,dtype=str)
                        candidates.append((str(sep)+'/'+encoding,x))
                    except (ValueError,UnicodeError,pd.errors.ParserError):pass
        for fmt,x in candidates:
            x=norm(x)
            if len(x)>1000:log['attempts'].append({'member':member,'format':fmt,'rows':len(x),'columns':list(x.columns)[:70]})
            if len(x) not in [1168,1169] or not required<=set(x) or x.columns.duplicated().any() or 'line' not in x:continue
            # Require source record IDs, not an arbitrary row count. A single
            # genuinely absent line is reported explicitly, never fabricated.
            ids=pd.to_numeric(x.line,errors='coerce')
            if not ids.notna().all() or not ids.between(1,1169).all() or ids.duplicated().any() or not ids.mod(1).eq(0).all():continue
            missing=sorted(set(range(1,1170))-set(ids.astype(int)))
            if len(missing)>1:continue
            if 'unicode' not in x and 'record_unicode' not in x:continue
            if x.species.notna().sum()<1100 or x.article_code.nunique()<200:continue
            log['missing_line_ids']=missing
            x.to_csv(root/'pollimcrop.csv',index=False)
            log.update(status='recovered',url=url,member=member,format=fmt,rows=len(x),source_sha256=hashlib.sha256(data).hexdigest(),download_sha256=hashlib.sha256(b).hexdigest(),columns=list(x.columns))
            return True
    return False
ok=False
urls=['https://ndownloader.figshare.com/files/43269153','https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41597-023-02797-6/MediaObjects/41597_2023_2797_MOESM1_ESM.zip','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10724254/supplementaryFiles']
try:
    base='https://pmc-oa-opendata.s3.amazonaws.com/'
    r=get(base+'?list-type=2&prefix=PMC10724254')
    for e in ET.fromstring(r.content).iter():
        if e.tag.endswith('}Key') and e.text and e.text.lower().endswith(('.zip','.csv')):
            urls.insert(0,base+e.text)
except Exception as e:log['attempts'].append({'route':'PMC S3 listing','error':str(e)})
for url in urls:
    try:
        ok=decode(get(url).content,url)
        log['attempts'].append({'url':url,'schema_match':ok})
        if ok:break
    except Exception as e:log['attempts'].append({'url':url,'error':str(e)})
if not ok:
    try:
        base='https://api.figshare.com/v2/'
        try:articles=get(base+'collections/6640595/versions/1/articles').json()
        except Exception:articles=get(base+'collections/6640595/articles').json()
        for a in articles[:8]:
            item=get(base+'articles/'+str(a['id'])).json()
            for f in item.get('files',[]):
                if not f['name'].lower().endswith(('.csv','.tsv','.zip','.txt','.xlsx','.xls')):continue
                url=f.get('downloadUrl') or f.get('download_url') or ('https://api.figshare.com/v2/file/download/'+str(f['id'])); b=get(url).content
                md5=f.get('computed_md5') or f.get('supplied_md5')
                if md5 and hashlib.md5(b).hexdigest()!=md5:raise ValueError('Figshare checksum mismatch')
                ok=decode(b,url)
                log['attempts'].append({'url':url,'schema_match':ok})
                if ok:break
            if ok:break
    except Exception as e:log['attempts'].append({'route':'Figshare collection','error':str(e)})
if not ok:log['status']='not_recovered_or_schema_mismatch'
(out/'POLLimCrop_RECOVERY.json').write_text(json.dumps(log,indent=2))
print(json.dumps(log),flush=True)
