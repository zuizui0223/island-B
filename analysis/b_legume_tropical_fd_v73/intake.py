"""Source discovery only; no guessed trait data or island outcomes."""
import re, json, sys, hashlib, pathlib, urllib.parse, zipfile
import requests
from bs4 import BeautifulSoup
import pandas as pd
p=pathlib.Path(sys.argv[1]); o=p/'results'; o.mkdir(exist_ok=True)
doi='10.3389/fevo.2021.699649'
title='Specialist Bee Species Are Larger and Less Phylogenetically Distinct Than Generalists in Tropical Plant–Bee Interaction Networks'
s=requests.Session(); s.headers['User-Agent']='island-B research source audit (public data; Python requests)'
report=[]; assets={}
def get(url, **kw):
    try:
        r=s.get(url,timeout=45,**kw)
        print('GET',r.status_code,r.url,r.headers.get('Content-Type'),len(r.content),flush=True)
        report.append({'url':url,'resolved':r.url,'http':r.status_code,'bytes':len(r.content),'content_type':r.headers.get('Content-Type')})
        return r if r.ok else None
    except Exception as e:
        report.append({'url':url,'error':str(e)}); print('GET_ERROR',url,repr(e),flush=True); return None
def candidate(url, origin):
    if url.startswith('http') and url not in assets: assets[url]=origin
for url in ['https://www.frontiersin.org/journals/ecology-and-evolution/articles/'+doi+'/full','https://www.frontiersin.org/articles/'+doi+'/full','https://www.frontiersin.org/articles/'+doi+'/xml']:
    r=get(url)
    if r is None: continue
    soup=BeautifulSoup(r.content,'html.parser')
    for e in soup.find_all(['a','supplementary-material','media','ext-link']):
        for key in ['href','xlink:href','data-href','data-url']:
            u=e.get(key,'')
            if not u: continue
            label=e.get_text(' ',strip=True)
            if re.search(r'\.(xlsx?|csv|zip|docx?|pdf|txt)(?:[?#]|$)',u,re.I) and ('supp' in label.lower() or 'supp' in u.lower() or re.search(r'699649[-_]s\d',u,re.I)):
                candidate(urllib.parse.urljoin(r.url,u),'publisher '+label[:80])
    # Embedded JSON / DOM assets, not fabricated file names.
    a=re.findall(r'https?[^"\'\s<>\\]+',r.text.replace('\\u002F','/').replace('\\/','/'))
    for u in a:
        if re.search(r'699649[-_]s\d|699649[^"\s]+supplement',u,re.I) and re.search(r'\.(xlsx?|csv|zip|docx?|pdf|txt)(?:[?#]|$)',u,re.I):
            candidate(u,'publisher embedded URL')
    print('PUBLISHER_RELEVANT_LINES',[(m.start(),r.text[max(0,m.start()-100):m.start()+150]) for m in list(re.finditer(r'699649[-_]s\d|supplementary.?file|supplementary.?material',r.text,re.I))[:18]],flush=True)
r=get('https://api.crossref.org/works/'+doi)
if r is not None:
    x=r.json().get('message',{}); print('CROSSREF',json.dumps({k:x.get(k) for k in ['relation','link','resource','URL']},ensure_ascii=False),flush=True)
r=get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',params={'query':'DOI:'+doi,'format':'json'})
if r is not None:
    print('EUROPEPMC',r.text[:3500],flush=True)
    for x in r.json().get('resultList',{}).get('result',[]):
        if x.get('pmcid'):
            candidate('https://www.ebi.ac.uk/europepmc/webservices/rest/'+x['pmcid']+'/supplementaryFiles','Europe PMC verified PMCID')
# Figshare public search: accept only exact related DOI/title from metadata; do not ingest unverified hits.
try:
    r=s.post('https://api.figshare.com/v2/articles/search',json={'search_for':'Specialist Bee Species Are Larger and Less Phylogenetically Distinct Than Generalists in Tropical Plant','limit':20},timeout=30)
    print('FIGSHARE_SEARCH',r.status_code,r.text[:4500],flush=True)
    if r.ok:
        for x in r.json():
            if 'specialist bee species are larger' not in x.get('title','').lower():continue
            f=get(x['url'])
            if f is not None:
                print('FIGSHARE_DETAIL',f.text[:4000],flush=True)
                if doi.lower() in f.text.lower():
                    for y in f.json().get('files',[]):candidate(y['downloadUrl'],'Figshare DOI-matched')
except Exception as e: print('FIGSHARE_ERROR',repr(e),flush=True)
# BBTD provenance: check all existing ITD reference strings, not just exact matched taxa.
b=pd.read_csv(p/'bbtd.csv',low_memory=False)
cols=[c for c in b.columns if re.sub('[^a-z]','',c.lower())=='intertegulardistancereferences']
assert len(cols)==1, list(b.columns)
ref=cols[0]; mask=b[ref].astype(str).str.contains(r'raiol|699649',case=False,regex=True)
print('BBTD_RAIOL',int(mask.sum()),b.loc[mask,ref].value_counts().to_dict(),flush=True)
b.loc[mask,[c for c in b.columns if c.lower() in {'genus','specific epithet','specificepithet'}]+cols].to_csv(o/'BBTD_RAIOL_REFERENCES.csv',index=False)
print('CANDIDATE_ASSETS',json.dumps(assets,ensure_ascii=False),flush=True)
for i,(u,origin) in enumerate(assets.items()):
    r=get(u)
    if r is None:continue
    name=pathlib.Path(urllib.parse.urlparse(r.url).path).name
    ct=r.headers.get('Content-Type','')
    disposition=r.headers.get('Content-Disposition','')
    print('ASSET',i,name,origin,ct,disposition,hashlib.sha256(r.content).hexdigest(),flush=True)
    if 'text/html' in ct or len(r.content)>30_000_000:continue
    # Audit only, store original byte hash and schema. No raw transfer to island model.
    f=p/f'asset_{i}_{name}';f.write_bytes(r.content)
    meta={'url':u,'origin':origin,'file':name,'type':ct,'disposition':disposition,'sha256':hashlib.sha256(r.content).hexdigest(),'bytes':len(r.content)}
    report.append(meta)
    if zipfile.is_zipfile(f):
        with zipfile.ZipFile(f) as z:
            print('ZIP_MEMBERS',z.namelist()[:60],flush=True)
            if '[Content_Types].xml' in z.namelist() and any(n.startswith('xl/') for n in z.namelist()):
                try:
                    x=pd.ExcelFile(f,engine='openpyxl')
                    for sheet in x.sheet_names:
                        d=pd.read_excel(x,sheet_name=sheet,header=None)
                        print('EXCEL_SCHEMA',i,sheet,d.shape,d.head(6).to_json(orient='values',force_ascii=False),flush=True)
                except Exception as e:print('EXCEL_ERROR',repr(e),flush=True)
    elif re.search(r'\.csv|\.txt',name+' '+disposition,re.I):
        print('TEXT_HEAD',r.content[:1800].decode('utf8','replace'),flush=True)
(o/'RAIOL_SOURCE_AUDIT.json').write_text(json.dumps(report,indent=2,ensure_ascii=False))
print('SOURCE_DISCOVERY_DONE',len(assets),'No ITD added absent verified schema and measurement provenance.',flush=True)
