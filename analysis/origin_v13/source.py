"""Public reference only. GloNAF 2.02, https://doi.org/10.5281/zenodo.17105725"""
import subprocess,json,hashlib,pathlib
out=pathlib.Path('verified')
out.mkdir()
def fetch(url):
 return subprocess.check_output(['curl','-fsSL','--max-time','35','--connect-timeout','10',url])
record=json.loads(fetch('https://zenodo.org/api/records/17105725'))
print([(f['key'],f['size']) for f in record['files']],flush=True)
print(record['metadata'].get('license'),flush=True)
(out/'metadata.json').write_text(json.dumps(record))
for f in sorted(record['files'],key=lambda f:f['size']):
 name=f['key']
 if not name.lower().endswith(('.csv','.zip','.gpkg','.txt','.geojson','.xlsx')) or f['size']>95000000:continue
 print(name,flush=True)
 try: data=fetch('https://zenodo.org/records/17105725/files/'+name.replace(' ','%20')+'?download=1')
 except subprocess.CalledProcessError: continue
 assert f['checksum']=='md5:'+hashlib.md5(data).hexdigest()
 (out/pathlib.Path(name).name).write_bytes(data)
