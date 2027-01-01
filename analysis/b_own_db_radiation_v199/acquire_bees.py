"""Stream/checksum the open 612 MB harmonized bee-plant file. Compress it
without changing records or sending the private roster."""
import pathlib,requests,json,hashlib,gzip
p=pathlib.Path('b_v199_bees');p.mkdir(exist_ok=True)
r=requests.get('https://zenodo.org/api/records/18303036',timeout=60);r.raise_for_status();v=r.json()
f=next(x for x in v['files'] if x['key']=='GloBI_Curated.csv');assert f['size']==611932610
q=requests.get(f['links']['self'],stream=True,timeout=(20,180));q.raise_for_status();h=hashlib.md5();n=0
dst=p/'GloBI_Curated.csv.gz'
with gzip.open(dst,'wb',compresslevel=3) as o:
 for b in q.iter_content(1048576):
  if b:h.update(b);n+=len(b);o.write(b)
assert n==f['size'] and h.hexdigest()==f['checksum'].split(':')[1]
with gzip.open(dst,'rt',encoding='utf-8-sig') as g:head=g.readline().strip()
assert 'taxon' in head.lower() or 'species' in head.lower()
(p/'receipt.json').write_text(json.dumps({'source':'10.5281/zenodo.18303036','raw_bytes':n,'raw_md5':h.hexdigest(),'compressed_sha256':hashlib.sha256(dst.read_bytes()).hexdigest(),'header':head},indent=2));print(n,dst.stat().st_size,head)
