"""Public Mendeley Data API, exact dataset version and checksums where available."""
import pathlib,requests,json,hashlib
P=pathlib.Path('b_v201_keasar');P.mkdir(exist_ok=True)
url='https://data.mendeley.com/public-api/datasets/3jv3h7c3bh/snapshot/1'
r=requests.get(url,timeout=(10,60));r.raise_for_status();d=r.json()
(P/'metadata.json').write_text(json.dumps(d,indent=2));a=[]
files=requests.get('https://data.mendeley.com/public-api/datasets/3jv3h7c3bh/files',params={'folder_id':'root','version':1},timeout=(15,60));files.raise_for_status();filelist=files.json();(P/'files_metadata.json').write_text(json.dumps(filelist,indent=2))
for f in (filelist if isinstance(filelist,list) else filelist.get('files',[])):
 name=f.get('filename') or f.get('name');c=f.get('content_details',{});u=c.get('download_url') or f.get('download_url')
 if not name or not u:continue
 try:
  r=requests.get(u,timeout=(15,120));r.raise_for_status();b=r.content
  if c.get('size') is not None:assert len(b)==c['size']
  if c.get('sha256_hash'):assert hashlib.sha256(b).hexdigest()==c['sha256_hash']
  (P/pathlib.Path(name).name).write_bytes(b);a.append(dict(name=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
 except Exception as e:a.append(dict(name=name,error=str(e)[:150]))
(P/'receipt.json').write_text(json.dumps(a,indent=2));print(a);assert any('sha256' in x for x in a)
