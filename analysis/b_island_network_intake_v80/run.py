"""v80: retrieve verified Dryad source bytes and discover network schemas."""
import csv,hashlib,io,json,re,zipfile
from pathlib import Path
import requests
from openpyxl import load_workbook
MANIFEST=json.loads(Path(__file__).with_name('manifest.json').read_text())
CAP=50_000_000
def inspect(name,b,depth=0):
    if depth>2:return {'status':'nested_cap'}
    if name.lower().endswith('.zip'):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert sum(f.file_size for f in z.infolist())<=CAP
            return {'kind':'zip','members':{f.filename:inspect(f.filename,z.read(f),depth+1) for f in z.infolist() if not f.is_dir()}}
    if name.lower().endswith(('.csv','.tsv','.txt')):
        for enc in ['utf-8-sig','cp1252','latin-1']:
            try:t=b.decode(enc);break
            except UnicodeDecodeError:continue
        try:d=csv.Sniffer().sniff(t[:15000],delimiters=',;\t')
        except csv.Error:return {'kind':'unresolved_text','bytes':len(b)}
        rows=list(csv.reader(io.StringIO(t),d));head=rows[0] if rows else []
        return {'kind':'delimited','encoding':enc,'delimiter':d.delimiter,'header':head,'rows':max(0,len(rows)-1),'ragged':sum(len(r)!=len(head) for r in rows[1:])}
    if name.lower().endswith('.xlsx'):
        w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        out={sh.title:{'rows_reported':sh.max_row,'columns_reported':sh.max_column,'first_row':[str(c) if c is not None else '' for c in next(sh.iter_rows(min_row=1,max_row=1,values_only=True),())]} for sh in w};w.close();return {'kind':'xlsx','sheets':out}
    if name.lower().endswith('.md'):return {'kind':'documentation','bytes':len(b)}
    return {'kind':'other','bytes':len(b)}
def main():
    out={}
    for key,z in MANIFEST.items():
        fs={}
        for f in z['files']:
            try:
                u='https://datadryad.org'+f['download_link'];r=requests.get(u,timeout=(25,120));r.raise_for_status();b=r.content
                assert len(b)==f['size'] and hashlib.sha256(b).hexdigest()==f['digest'],'size or digest mismatch'
                fs[f['path']]={'status':'verified','schema':inspect(f['path'],b),'sha256':f['digest'],'bytes':len(b)}
            except Exception as e:fs[f['path']]={'status':'blocked','detail':str(e)[:350]}
        out[key]={'doi':z['doi'],'version':z['version'],'files':fs}
    result={'scope':'Source-byte and schema validation; no inference or independent replication claim. Data catalog is a source index, not a species interaction dataset.','sources':out}
    Path('V80.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n');print('V80_RESULT',json.dumps(result,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
