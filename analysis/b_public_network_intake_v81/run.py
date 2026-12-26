"""v81: open network archives; acquisition + structural audit, no fabricated links."""
import csv,hashlib,io,json,re,zipfile
from pathlib import Path
import requests
from openpyxl import load_workbook
S=requests.Session();S.headers['User-Agent']='Island-B scholarly public archive intake'
CAP=120_000_000
def fetch(url,expected=None):
    buf=bytearray()
    with S.get(url,stream=True,timeout=(25,120)) as r:
        r.raise_for_status()
        for chunk in r.iter_content(1024*512):
            buf.extend(chunk)
            if len(buf)>CAP:raise ValueError('size cap')
    b=bytes(buf)
    if expected:assert len(b)==expected[0] and hashlib.md5(b).hexdigest()==expected[1].split(':',1)[1]
    return b
def csvinfo(b):
    for enc in ['utf-8-sig','cp1252','latin-1']:
        try:s=b.decode(enc);break
        except UnicodeDecodeError:continue
    try:d=csv.Sniffer().sniff(s[:30000],delimiters=',;\t')
    except csv.Error:return {'kind':'unresolved_delimiter','bytes':len(b)}
    it=csv.reader(io.StringIO(s),d);head=next(it,[]);n=0;bad=0
    for r in it:
        if not r:continue
        n+=1;bad+=len(r)!=len(head)
    return {'kind':'delimited','encoding':enc,'delimiter':d.delimiter,'header':head[:100],'header_columns':len(head),'rows':n,'ragged_rows':bad}
def schema(name,b,depth=0):
    if name.lower().endswith('.zip') and depth<2:
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            fs=[f for f in z.infolist() if not f.is_dir()]
            assert sum(f.file_size for f in fs)<=CAP
            # Inventory every member; repetitive network matrices only inspect representative examples.
            meta=[{'path':f.filename,'bytes':f.file_size,'crc32':f'{f.CRC:08x}'} for f in fs]
            select=fs if len(fs)<=35 else [f for f in fs if any(k in Path(f.filename).name.lower() for k in ['metadata','networks.csv','all_interactions','readme','all_edges','reference'])][:25]+fs[:10]
            return {'kind':'zip','member_count':len(fs),'members':meta,'schemas':{f.filename:schema(f.filename,z.read(f),depth+1) for f in {f.filename:f for f in select}.values()}}
    if name.lower().endswith(('.csv','.tsv','.txt')):return csvinfo(b)
    if name.lower().endswith('.xlsx'):
        w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        o={sh.title:{'rows_reported':sh.max_row,'cols_reported':sh.max_column,'first_row':[str(c) if c is not None else '' for c in next(sh.iter_rows(min_row=1,max_row=1,values_only=True),())][:100]} for sh in w};w.close();return {'kind':'xlsx','sheets':o}
    return {'kind':'other','bytes':len(b)}
def describe(name,b):return {'status':'verified_bytes','bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'schema':schema(name,b)}
def main():
    out={'dore':{},'web_of_life':{},'scope':'Public source acquisition/schema only; cite original network publications, check dependence among sources. No visitation-equals-pollination or island effect claim.'}
    try:
        r=S.get('https://zenodo.org/api/records/4300427',timeout=60);r.raise_for_status();z=r.json();m=z['metadata']
        assert 'pollinat' in m['title'].casefold()
        out['dore']={'title':m['title'],'doi':m.get('doi'),'record_id':z.get('id'),'license':m.get('license'),'files':{}}
        for f in z['files']:
            try:out['dore']['files'][f['key']]=describe(f['key'],fetch(f['links']['self'],(f['size'],f['checksum'])))
            except Exception as e:out['dore']['files'][f['key']]={'status':'blocked','error':str(e)[:300]}
    except Exception as e:out['dore']={'status':'blocked','error':str(e)[:300]}
    for name,url in {'networks.csv':'https://www.web-of-life.es/api/v1/networks.csv','everything.zip':'https://www.web-of-life.es/download/everything/'}.items():
        try:
            b=fetch(url);out['web_of_life'][name]=describe(name,b)
        except Exception as e:out['web_of_life'][name]={'status':'blocked','error':str(e)[:300]}
    Path('V81.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    # Exclude thousands of repetitive archive member metadata from workflow log; artifact preserves them.
    def trim(o):
        if isinstance(o,dict):return {k:trim(v) for k,v in o.items() if k!='members'}
        if isinstance(o,list):return [trim(i) for i in o]
        return o
    print('V81_RESULT',json.dumps(trim(out),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
