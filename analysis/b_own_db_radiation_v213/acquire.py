"""Public original data acquisition, no private data. Preserve full source columns
on selected georeferenced records, retain checksum and published archive metadata."""
import pathlib,requests,json,hashlib,concurrent.futures,zipfile,io,xml.etree.ElementTree as ET,re,gzip,pandas as pd
P=pathlib.Path('b_v213_sources');P.mkdir(exist_ok=True)
def get(u,timeout=90):
 r=requests.get(u,timeout=(15,timeout),headers={'User-Agent':'IslandB ecological source retrieval'});r.raise_for_status();return r
def save(d,n,r):
 b=r.content;assert len(b)>30
 if n.endswith('.zip'):assert zipfile.is_zipfile(io.BytesIO(b))
 if n.endswith('.gz'):assert b.startswith(b'\x1f\x8b')
 (d/n).write_bytes(b);return dict(name=n,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),url=r.url)
def zen(d,id,files=None):
 r=get('https://zenodo.org/api/records/'+str(id));out=[save(d,'metadata.json',r)]
 for f in r.json()['files']:
  if files is not None and f['key'] not in files:continue
  a=get(f['links']['self'],180);rec=save(d,f['key'],a);rec['md5_ok']=hashlib.md5(a.content).hexdigest()==f['checksum'].split(':')[-1];assert rec['md5_ok'];out.append(rec)
 return out
def eup(d):
 # Versioned upstream raw, with archive fallback. Retain only the original CSV/metadata.
 base='https://raw.githubusercontent.com/JoseBSL/EuPPollNet/54bcb8e/Data/3_Final_data/'
 try:return [save(d,k,get(base+k,180)) for k in ['Interaction_data.csv.gz','Metadata.csv']]
 except Exception:
  z=get('https://zenodo.org/records/15183272/files/JoseBSL/EuPPollNet-v1.3.0.zip?download=1',180);assert hashlib.md5(z.content).hexdigest()=='ad72544cdd0b7742199bccc55b729771'
  a=zipfile.ZipFile(io.BytesIO(z.content));out=[]
  for n in a.namelist():
   if n.endswith('/3_Final_data/Interaction_data.csv.gz') or n.endswith('/3_Final_data/Metadata.csv'):
    b=a.read(n);p=d/pathlib.Path(n).name;p.write_bytes(b);out.append(dict(name=p.name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),archive_member=n))
  assert len(out)==2;return out
def curated(d):
 r=get('https://zenodo.org/api/records/18303036');out=[save(d,'metadata.json',r)]
 f=next(x for x in r.json()['files'] if x['key']=='GloBI_Curated.csv')
 p=d/'raw.csv';h=hashlib.md5();sha=hashlib.sha256()
 with requests.get(f['links']['self'],timeout=(30,180),stream=True) as q:
  q.raise_for_status()
  with p.open('wb') as w:
   for b in q.iter_content(2**20):w.write(b);h.update(b);sha.update(b)
 assert h.hexdigest()=='a8e280aad62f2f6d99ff00f84ef30cd1'
 cols=pd.read_csv(p,nrows=0,encoding='latin1').columns.tolist()
 print('curated columns',cols,flush=True)
 # All georeferenced records, no selection by taxa/endemism/outcome. Preserve
 # taxonomy, coordinates, dates, interaction type, dataset and specimen provenance.
 norm=lambda s:re.sub('[^a-z]','',s.lower())
 lat=[c for c in cols if norm(c) in ['latitude','decimallatitude','lat','interactionlatitude','sourcelatitude','locationlatitude']]
 lon=[c for c in cols if norm(c) in ['longitude','decimallongitude','lon','long','interactionlongitude','sourcelongitude','locationlongitude']]
 if not lat:lat=[c for c in cols if 'latitude' in c.lower() or c=='y']
 if not lon:lon=[c for c in cols if 'longitude' in c.lower() or c=='x']
 assert lat and lon,(cols,lat,lon)
 # Preserve original all fields for valid location rows but retain a thin,
 # lossless projection for fields unrelated to the biotic claim (metadata/derived
 # taxonomy descriptors can be recovered from pinned original checksum).
 keep=[c for c in cols if re.search('taxon|species|genus|family|order|class|name|lat|lon|interact|relation|source|reference|citation|date|basis|institution|collection|catalog|occurrence|dataset|event|record|country|locality|url|id|link|coordinate|uncertainty|precision|bee|plant',c,re.I)]
 keep=cols  # retain all original columns, including x/y
 total=valid=0
 with gzip.open(d/'georeferenced.csv.gz','wt') as w:
  for x in pd.read_csv(p,chunksize=50000,dtype=str,low_memory=False,encoding='latin1'):
   total+=len(x);a=pd.to_numeric(x[lat[0]],errors='coerce');b=pd.to_numeric(x[lon[0]],errors='coerce')
   z=x[a.between(-90,90)&b.between(-180,180)&~(a.eq(0)&b.eq(0))];z[keep].to_csv(w,index=False,header=valid==0);valid+=len(z)
 m=dict(rows=total,georeferenced=valid,columns=cols,retained=keep,latitude=lat[0],longitude=lon[0],original_md5=h.hexdigest(),original_sha256=sha.hexdigest(),output_sha256=hashlib.sha256((d/'georeferenced.csv.gz').read_bytes()).hexdigest())
 (d/'projection_receipt.json').write_text(json.dumps(m,indent=2));out.append(m);return out
def pmc(d,doi):
 q=get('https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:'+doi+'&format=json').json()['resultList']['result']
 pmc=next(z['pmcid'] for z in q if z.get('pmcid'));r=get('https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix='+pmc)
 out=[save(d,'listing.xml',r)]
 for e in ET.fromstring(r.content).findall('.//{*}Contents'):
  k=e.find('{*}Key').text;size=int(e.find('{*}Size').text)
  if size<35_000_000 and k.lower().endswith(('.xlsx','.xls','.csv','.tsv','.zip','.xml','.pdf','.docx','.txt')):
   try:out.append(save(d,k.replace('/','_'),get('https://pmc-oa-opendata.s3.amazonaws.com/'+k)))
   except Exception:pass
 return out
def dryad(d,doi):
 r=get('https://datadryad.org/api/v2/datasets/doi%3A'+doi);out=[save(d,'metadata.json',r)]
 version=r.json()['_links']['latestVersion']['href'];a=get('https://datadryad.org'+version+'/files');out.append(save(d,'files.json',a))
 for f in a.json()['_embedded']['stash:files']:
  try:out.append(save(d,f['path'],get('https://datadryad.org'+f['_links']['stash:download']['href'])))
  except Exception as e:out.append(dict(name=f['path'],error=str(e)[:200]))
 return out
def one(k,f):
 d=P/k;d.mkdir(exist_ok=True)
 try:return k,dict(ok=True,files=f(d))
 except Exception as e:return k,dict(ok=False,error=str(e)[:500])
S={'euppollnet':eup,'curated_bee2026':curated,'galapagos_birds2015':lambda d:pmc(d,'10.1038/ncomms7376'),'galapagos2013':lambda d:pmc(d,'10.1098/rspb.2012.3040'),'seychelles2026':lambda d:dryad(d,'10.5061/dryad.44j0zpcww'),'kent2025':lambda d:dryad(d,'10.5061/dryad.9p8cz8wtm')}
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as e:rec=dict(e.map(lambda z:one(*z),S.items()))
(P/'receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2),flush=True)
assert any(x['ok'] for x in rec.values())
