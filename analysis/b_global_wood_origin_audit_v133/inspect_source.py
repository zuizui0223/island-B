"""Inventory exact publisher bytes without inferring label meaning from column names."""
from pathlib import Path
import argparse, hashlib, zipfile, json
import pandas as pd
def inspect(path):
    z=zipfile.ZipFile(path)
    inventory=[]
    for f in z.infolist():
        row=dict(path=f.filename,size=f.file_size)
        if f.is_dir():continue
        if f.file_size < 10_000_000 and f.filename.lower().endswith(('.csv','.tsv','.txt','.xlsx','.xls')) and not f.filename.startswith('__MACOSX'):
            try:
                with z.open(f) as h:
                    if f.filename.lower().endswith(('.xlsx','.xls')):
                        x=pd.ExcelFile(h);row['sheets']={s:[str(c) for c in pd.read_excel(x,s,nrows=2).columns] for s in x.sheet_names}
                    else:
                        x=pd.read_csv(h,sep=None,engine='python',nrows=3);row['columns']=list(map(str,x.columns))
                        row['preview']=x.fillna('').astype(str).to_dict('records')
            except Exception as e:row['inspection_error']=str(e)
        inventory.append(row)
    return inventory
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive');p.add_argument('out');a=p.parse_args()
    out=Path(a.out);inv=inspect(a.archive)
    (out/'ZIZKA_INVENTORY.json').write_text(json.dumps(inv,indent=2,ensure_ascii=False))
    print('ZIZKA ARCHIVE FILES',len(inv))
    for r in inv:
        print(r['path'],r['size'],r.get('columns',r.get('sheets','')),flush=True)
        if any(k in r['path'].lower() for k in ('wood','shift','insular')):
            if 'preview' in r:print('PREVIEW',json.dumps(r['preview'],ensure_ascii=False)[:3000],flush=True)
