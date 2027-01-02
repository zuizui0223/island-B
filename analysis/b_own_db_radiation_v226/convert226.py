from pathlib import Path
import zipfile,hashlib,json,pyreadr
p=Path('b_v226_traits');out=Path('b_v226_converted');out.mkdir(exist_ok=True)
z=zipfile.ZipFile(next(p.glob('*pollimetry*.zip')));rec={}
for file in ['pollimetry_dataset','bee_mean_dataset','hov_mean_dataset']:
 f=next(n for n in z.namelist() if n.endswith('/data/'+file+'.rdata'));a=out/(file+'.rdata');a.write_bytes(z.read(f));d=pyreadr.read_r(str(a))[file];d.to_csv(out/(file+'.csv'),index=False);rec[file]={'sha256':hashlib.sha256(a.read_bytes()).hexdigest(),'rows':len(d),'columns':list(d.columns)}
 a.unlink()
print(rec);(out/'receipt.json').write_text(json.dumps(rec,indent=2))
