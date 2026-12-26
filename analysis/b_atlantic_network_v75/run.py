"""v75: direct-source archived table discovery, not a biological result."""
import csv, hashlib, io, json, re, zipfile
from pathlib import Path
import requests
from openpyxl import load_workbook
URL='https://zenodo.org/api/records/6330088'
LIMIT=100_000_000
def schema(name,b):
    if len(b)>LIMIT:raise ValueError('table exceeds byte cap')
    suffix=Path(name).suffix.lower()
    if suffix=='.zip':
        out={}
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert sum(x.file_size for x in z.infolist())<=LIMIT,'expanded archive cap'
            for x in z.infolist():
                if not x.is_dir():out[x.filename]=schema(x.filename,z.read(x))
        return {'kind':'zip','members':out}
    if suffix in ('.csv','.tsv','.txt'):
        for enc in ('utf-8-sig','cp1252','latin-1'):
            try:t=b.decode(enc);break
            except UnicodeDecodeError:continue
        try:d=csv.Sniffer().sniff(t[:25000],delimiters=',;\t|')
        except csv.Error:return {'kind':'text','encoding':enc,'bytes':len(b),'schema':'delimiter unresolved'}
        f=csv.reader(io.StringIO(t),d);head=next(f,[])
        rows=0;bad=0
        for r in f:
            if not r:continue
            rows+=1;bad+=len(r)!=len(head)
        # Do not export body records or free-text fields.
        return {'kind':'delimited','encoding':enc,'delimiter':d.delimiter,'header':head,'rows':rows,'ragged_rows':bad}
    if suffix in ('.xlsx','.xlsm'):
        w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        q={}
        for sh in w:
            row=next(sh.iter_rows(min_row=1,max_row=1,values_only=True),())
            q[sh.title]={'header':[str(c) if c is not None else '' for c in row],'reported_rows':sh.max_row,'reported_columns':sh.max_column}
        w.close();return {'kind':'excel','sheets':q}
    return {'kind':'non_tabular_or_unresolved','bytes':len(b)}
def main():
    r=requests.get(URL,timeout=60);r.raise_for_status();z=r.json()
    m=z['metadata'];assert 'atlantic' in m['title'].casefold() and 'invertebrate' in m['title'].casefold(),m['title']
    files={}
    for f in z['files']:
        sz=f['size'];assert 0<=sz<=LIMIT
        h=hashlib.md5();data=bytearray()
        with requests.get(f['links']['self'],stream=True,timeout=(25,100)) as r:
            r.raise_for_status()
            for chunk in r.iter_content(1024*1024):
                data.extend(chunk);h.update(chunk);assert len(data)<=sz
        assert len(data)==sz and f['checksum']=='md5:'+h.hexdigest()
        files[f['key']]={'bytes':sz,'checksum':f['checksum'],'schema':schema(f['key'],bytes(data))}
    out={'doi':m.get('doi'),'record_id':z.get('id'),'title':m['title'],'license':m.get('license'),'files':files,'scope':'Direct source schema audit only. No independent-study assumption, no interaction strength or island effect estimated.'}
    Path('V75.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    print('V75_RESULT',json.dumps(out,ensure_ascii=False),flush=True)
if __name__=='__main__':
    assert schema('x.csv',b'plant,visitor\nA,B\n')['rows']==1
    main()
