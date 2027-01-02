"""Stream public DoPI v2.0 (385 MB), verify full archive digest and retain
public geographically relevant Macaronesian candidate observations.
No private coordinates or roster uploaded. Exact island join is downstream."""
import requests,pathlib,hashlib,json,pandas as pd, re, numpy as np
P=pathlib.Path('b_v215_dopi');P.mkdir(exist_ok=True)
URL='https://zenodo.org/api/records/22876365/files/'
r=requests.get(URL+'README.md/content',timeout=60);r.raise_for_status();(P/'README.md').write_bytes(r.content)
md=hashlib.md5();sha=hashlib.sha256();tmp=P/'raw.csv'
with requests.get(URL+'DoPI_dataset_2.0.csv/content',stream=True,timeout=(15,180)) as r:
 r.raise_for_status()
 with tmp.open('wb') as f:
  for b in r.iter_content(1024*1024):
   if b:f.write(b);md.update(b);sha.update(b)
assert md.hexdigest()=='d1c76fc0fd4df6a6828550c5866e4af1'
t=pd.read_csv(tmp,nrows=5,low_memory=False);print(t.columns.tolist(),flush=True)
# Geolocation column discovery is exact on normalized heading; fail closed if not found.
norm=lambda x:re.sub('[^a-z0-9]','',x.lower())
cols={norm(c):c for c in t.columns}
lat=next((cols[k] for k in ['latitude','decimallatitude','lat'] if k in cols),None);lon=next((cols[k] for k in ['longitude','decimallongitude','long','lon'] if k in cols),None)
geo=[c for c in t.columns if any(a in norm(c) for a in ['location','locality','country','region','site','island'])]
assert lat and lon and geo,(lat,lon,geo)
hits=0;n=0
pat=r'azores|açores|azorean|canar|madeira|porto santo|cap[e ]?verd|cabo verde|tenerife|fuerteventura|lanzarote|gomera|el hierro|gran canaria|la palma|terceira|são miguel|sao miguel|santa maria|faial|graciosa|são jorge|sao jorge|corvo|flores'
for z in pd.read_csv(tmp,chunksize=100000,low_memory=False):
 n+=len(z);a=pd.to_numeric(z[lat],errors='coerce');b=pd.to_numeric(z[lon],errors='coerce')
 keep=(a.between(25,30)&b.between(-19,-12))|(a.between(36,41)&b.between(-32,-24))|(a.between(30,34)&b.between(-18,-15))|(a.between(14,18)&b.between(-26,-22))
 for c in geo:keep|=z[c].astype(str).str.contains(pat,case=False,regex=True,na=False)
 q=z[keep];q.to_csv(P/'macaronesia_candidates.csv.gz',mode='a' if hits else 'w',header=not hits,index=False,compression='gzip');hits+=len(q)
tmp.unlink()
(P/'receipt.json').write_text(json.dumps({'rows':n,'candidates':hits,'md5':md.hexdigest(),'sha256':sha.hexdigest(),'lat':lat,'lon':lon,'geographic_metadata':geo,'columns':list(t.columns)},indent=2));print(n,hits,flush=True)
