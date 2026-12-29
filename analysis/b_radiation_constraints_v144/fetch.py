import hashlib, json, pathlib, sys, time, urllib.request, zipfile
import pandas as pd

out=pathlib.Path(sys.argv[1]); out.mkdir(parents=True,exist_ok=True)
root='41467_2024_51556_MOESM'
manifest={}
for label, num in [('checklists',4),('islands',6),('radiations',7)]:
    name=f'{root}{num}_ESM.xlsx'
    urls=[f'https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41467-024-51556-7/MediaObjects/{name}',f'https://pmc.ncbi.nlm.nih.gov/articles/instance/11343744/bin/{name}']
    attempts=[];p=out/f'{label}.xlsx'
    for u in urls:
        try:
            req=urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0 (academic reproducibility; island-B)'})
            with urllib.request.urlopen(req,timeout=60) as r: b=r.read(100_000_001); final=r.url
            if len(b)>100_000_000: raise ValueError('size limit exceeded')
            p.write_bytes(b)
            if not zipfile.is_zipfile(p):raise ValueError('not a ZIP workbook')
            with pd.ExcelFile(p,engine='openpyxl') as wb:
                sheets={n:[str(c) for c in pd.read_excel(wb,sheet_name=n,nrows=0).columns] for n in wb.sheet_names}
            manifest[label]={'url':u,'final_url':final,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'sheets':sheets,'attempts':attempts}
            break
        except Exception as e:
            attempts.append({'url':u,'error':str(e)});p.unlink(missing_ok=True)
    else:manifest[label]={'attempts':attempts,'status':'unavailable'}
    (out/'source_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False))
# Optional published wood-transition source metadata; no guessed species labels.
try:
    u='https://zenodo.org/api/records/6325640'
    with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'island-B reproducibility'}),timeout=40) as r: d=json.load(r)
    manifest['wood_transition_source']={'url':u,'doi':d.get('doi'),'files':[{'key':x.get('key'),'size':x.get('size'),'checksum':x.get('checksum')} for x in d.get('files',[])]}
except Exception as e:manifest['wood_transition_source']={'status':'unavailable','error':str(e)}
(out/'source_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False))
if any(not (out/f'{k}.xlsx').exists() for k in ('checklists','islands')): raise SystemExit('Required original workbooks unavailable; read source_manifest.json')
