"""Retrieve source-coded floral symmetry without creating new inferred traits."""
import pathlib,hashlib,json,requests,pyreadr
p=pathlib.Path('b_v199_symmetry');p.mkdir(exist_ok=True)
v=requests.get('https://zenodo.org/api/records/6547106',timeout=60);v.raise_for_status();v=v.json()
(p/'metadata.json').write_text(json.dumps(v,indent=2))
receipt=[]
for f in v['files']:
 if f['key'] not in ['AngSplist_Symmetry20230625_Updated.rdata','README.txt']:continue
 r=requests.get(f['links']['self'],timeout=100);r.raise_for_status();b=r.content
 assert hashlib.md5(b).hexdigest()==f['checksum'].split(':')[1]
 fn=p/f['key'];fn.write_bytes(b)
 receipt.append({'file':fn.name,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)})
 if fn.suffix=='.rdata':
  for name,df in pyreadr.read_r(str(fn)).items():
   if df is None:continue
   out=p/(str(name)+'.csv.gz');df.to_csv(out,index=True)
   receipt.append({'file':out.name,'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'rows':len(df),'columns':list(map(str,df.columns))})
   print(name,df.shape,list(df.columns))
(p/'receipt.json').write_text(json.dumps(receipt,indent=2))
assert any('rows' in i for i in receipt)
