"""v78: source intake of Brazilian bee trait expansion and island network candidates."""
import hashlib,io,json,re,time,zipfile,csv
from pathlib import Path
import requests
from openpyxl import load_workbook
BASE='https://static-content.springer.com/esm/art%3A10.1007%2Fs00442-025-05828-8/MediaObjects/'
SPRINGER={f'MOESM{i}':BASE+f'442_2025_5828_MOESM{i}_ESM.xlsx' for i in [2,3]}
DRYAD={'network_catalog':'10.5061/dryad.ffbg79d8z','continental_oceanic':'10.5061/dryad.t76hdr8bj','aride_seasonal':'10.5061/dryad.44j0zpcww'}
S=requests.Session();S.headers['User-Agent']='Island-B scholarly data schema audit/1.0'
CAP=50_000_000
def get(url):
    with S.get(url,timeout=(25,90),stream=True) as r:
        r.raise_for_status();buf=bytearray()
        for b in r.iter_content(1024*512):
            buf.extend(b)
            if len(buf)>CAP:raise ValueError('size cap')
        return bytes(buf),r.url
def sheets(b):
    w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    result={}
    for sh in w:
        rows=list(sh.iter_rows(min_row=1,max_row=min(10,sh.max_row or 10),values_only=True))
        candidates=[]
        for idx,row in enumerate(rows):
            terms=['' if c is None else str(c).strip() for c in row]
            score=sum(bool(re.search(r'\b(species|family|genus|taxon|sex|worker|female|male|itd|intertegular|inter-tegular|body size|reference|source|accuracy|proboscis|plant|pollinator|visitor|latitude|longitude|network)\b',x,re.I)) for x in terms)
            if score>=2:candidates.append((score,idx,terms))
        if candidates:
            score,idx,fields=max(candidates,key=lambda r:(r[0],-r[1]))
            # Only return a probable header, not individual measurement rows.
            header={'row':idx+1,'fields':fields,'keyword_hits':score}
        else:header={'status':'header_not_resolved'}
        result[sh.title]={'rows_reported':sh.max_row,'columns_reported':sh.max_column,'header':header}
    w.close();return result
def dryad(doi):
    from urllib.parse import quote,urljoin
    u='https://datadryad.org/api/v2/datasets/'+quote('doi:'+doi,safe='')
    r=S.get(u,timeout=45);r.raise_for_status();d=r.json()
    ver=d.get('_links',{}).get('stash:version',{}).get('href')
    if not ver:
        return {'doi':doi,'title':d.get('title'),'status':'version_link_unresolved','link_keys':list(d.get('_links',{}))}
    vr=S.get(urljoin(u,ver),timeout=45);vr.raise_for_status();v=vr.json()
    fl=v.get('_links',{}).get('stash:files',{}).get('href')
    if not fl:return {'doi':doi,'title':d.get('title'),'status':'file_link_unresolved','version_link':ver,'link_keys':list(v.get('_links',{}))}
    r=S.get(urljoin(u,fl),timeout=45);r.raise_for_status();j=r.json();fs=j.get('_embedded',{}).get('stash:files',[])
    return {'doi':doi,'title':d.get('title'),'status':'version_file_inventory' if fs else 'empty_file_inventory','version_link':ver,'file_link':fl,'files':[{'path':f.get('path'),'size':f.get('size'),'mimeType':f.get('mimeType'),'digest':f.get('digest'),'download_link':f.get('_links',{}).get('stash:download',{}).get('href')} for f in fs]}
def main():
    out={'scope':'Source acquisition/schema only, no fabricated trait values or ecological inference. BBTD species-level body size literature and measurement; caste/sex/source not assumed. Distinct datasets may share observations. Dryad inventory is not acquisition.','bbtd':{},'dryad':{}}
    for name,url in SPRINGER.items():
        try:
            b,final=get(url);assert zipfile.is_zipfile(io.BytesIO(b))
            z=sheets(b);out['bbtd'][name]={'status':'verified_xlsx','url':url,'final_url':final,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'sheets':z}
        except Exception as e:out['bbtd'][name]={'status':'blocked','url':url,'error':str(e)[:400]}
    for name,doi in DRYAD.items():
        try:out['dryad'][name]=dryad(doi)
        except Exception as e:out['dryad'][name]={'doi':doi,'status':'blocked','error':str(e)[:400]}
    Path('V78.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n');print('V78_RESULT',json.dumps(out,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
