"""Documented field sources, direct original papers and TREFL citation data.
Never accept hypothesized syndromes as actual observed links."""
import pathlib,json,hashlib,requests,concurrent.futures
P=pathlib.Path('b_v210_field');P.mkdir(exist_ok=True)
def get(url):
 r=requests.get(url,timeout=(15,50),headers={'User-Agent':'IslandB public ecological source acquisition'});r.raise_for_status();return r
def save(name,r):
 b=r.content;assert len(b)>100
 if name.endswith('.pdf'):assert b.startswith(b'%PDF')
 (P/name).write_bytes(b);return dict(file=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),url=r.url)
def trefl():
 r=get('https://dataverse.ird.fr/api/datasets/:persistentId/?persistentId=doi:10.23708/IIEM0E');j=r.json();save('trefl_metadata.json',r)
 res=[]
 for f in j['data']['latestVersion']['files']:
  x=f['dataFile'];name=pathlib.Path(x['filename']).name
  if x['filesize']>25000000:continue
  try:res.append(save('trefl_'+name,get('https://dataverse.ird.fr/api/access/datafile/'+str(x['id'])+'?format=original')))
  except Exception as e:res.append(dict(file=name,error=str(e)[:500]))
 return res
urls={'echium_hierrense.pdf':'https://lacertilia.de/AF/Bibliografie/BIB_17026.pdf','aslan_clermontia.pdf':'https://bpb-us-e1.wpmucdn.com/sites.ucsc.edu/dist/e/1767/files/2024/07/Aslan-et-al-2013-ConsBio.pdf','schiedea.pdf':'https://onlinelibrary.wiley.com/doi/pdfdirect/10.1111/nph.14254','aeonium.html':'https://www.sciencedirect.com/science/article/pii/S0367253009000322','dubautia.html':'https://www.sciencedirect.com/science/article/pii/S0367253025000131','thesis.pdf':'https://www.tesisenred.net/bitstream/handle/10803/671456/tjje1de1.pdf?isAllowed=y&sequence=1','reunion_review.pdf':'https://reunion-parcnational.fr/sites/reunion/files/2026-07/Actes_GECOBIO_Edition%202025.pdf'}
def safe(k):
 try:return k,trefl() if k=='trefl' else save(k,get(urls[k]))
 except Exception as e:return k,{'error':str(e)[:500]}
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as e:r=dict(e.map(safe,[*urls,'trefl']))
(P/'receipt.json').write_text(json.dumps(r,indent=2));print(r)
