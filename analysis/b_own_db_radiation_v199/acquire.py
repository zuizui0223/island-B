"""Retrieve open, versioned data. No private records leave the owner workspace."""
import pathlib,hashlib,json,concurrent.futures,zipfile,io,re
import requests
P=pathlib.Path('b_v199_sources');P.mkdir(exist_ok=True)
spec={'thebault':'6630184','dopi':'15224385','harmonized_bees':'18303036','specialization':'19118146','amami_hif':'21938231','canary_archive':'4998598','nz_traits':'7618753'}
def get(u):
 r=requests.get(u,timeout=(15,105),headers={'User-Agent':'IslandB research data acquisition'});r.raise_for_status();return r.content
def job(kv):
 k,val=kv;d=P/k;d.mkdir(exist_ok=True);r={'record':val,'files':[]}
 try:
  v=json.loads(get('https://zenodo.org/api/records/'+val));(d/'metadata.json').write_text(json.dumps(v,indent=2));r['title']=v['metadata']['title'];r['doi']=v.get('doi')
  for f in v.get('files',[]):
   name=f['key'];size=f['size']; rec={'name':name,'bytes':size}
   if size>120_000_000 or name.lower().endswith(('.pdf',)) and k not in ['thebault','canary_archive']:
    rec['skip']='size/type';r['files'].append(rec);continue
   try:
    b=get(f['links']['self']);assert len(b)==size
    h,expected=f['checksum'].split(':',1);assert hashlib.new(h,b).hexdigest()==expected
    fn=d/pathlib.Path(name).name;fn.write_bytes(b);rec['sha256']=hashlib.sha256(b).hexdigest()
    if zipfile.is_zipfile(fn):
     with zipfile.ZipFile(fn) as z:rec['members']=[dict(name=x.filename,bytes=x.file_size) for x in z.infolist()]
   except Exception as e:rec['error']=str(e)[:200]
   r['files'].append(rec)
 except Exception as e:r['error']=str(e)[:250]
 print(k,r.get('title'),[(f['name'],f.get('sha256','-')[:8],f.get('error')) for f in r['files']],r.get('error'),flush=True);return k,r
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:r=dict(pool.map(job,spec.items()))
(P/'receipt.json').write_text(json.dumps(r,indent=2));assert any('sha256' in f for x in r.values() for f in x['files'])
