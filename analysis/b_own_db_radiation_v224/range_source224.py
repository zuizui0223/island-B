import requests,json,pathlib,hashlib
P=pathlib.Path('b_v224_range');P.mkdir(exist_ok=True)
u='https://api.figshare.com/v2/articles/18857654/versions/8'
r=requests.get(u,timeout=45);r.raise_for_status();j=r.json()
(P/'metadata.json').write_text(json.dumps(j,indent=2))
for f in j['files']:
 n=pathlib.Path(f['name']).name
 if any(n.lower().endswith(e) for e in ['.csv','.xlsx','.zip','.rds','.txt','.r','.md']):
  r=requests.get(f['download_url'],timeout=90);r.raise_for_status();assert hashlib.md5(r.content).hexdigest()==f['computed_md5'];(P/n).write_bytes(r.content)
  print(n,len(r.content),hashlib.sha256(r.content).hexdigest(),flush=True)
