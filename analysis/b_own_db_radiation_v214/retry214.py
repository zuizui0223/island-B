"""Use the publication's explicitly released Figshare share link, never credentials."""
import pathlib,requests,zipfile,io,json,hashlib,concurrent.futures
P=pathlib.Path('b_v214_retry');P.mkdir(exist_ok=True)
tok='0b1bf854281c21f25a17'
urls=[
 ('figshare_shared_file','https://figshare.com/ndownloader/files/63043747?private_link='+tok),
 ('figshare_shared_article','https://figshare.com/ndownloader/articles/31431079/versions/1?private_link='+tok),
 ('figshare_api_file','https://api.figshare.com/v2/file/download/63043747?private_link='+tok),
 ('figshare_public_file','https://api.figshare.com/v2/file/download/63043747'),
 ('figshare_public_metadata','https://api.figshare.com/v2/articles/31431079'),
 ('figshare_shared_metadata','https://api.figshare.com/v2/articles/31431079?private_link='+tok),
 ('abe_pmc_html','https://pmc.ncbi.nlm.nih.gov/articles/PMC2803473/?report=classic'),
 ('abe_pmc_bioc','https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_xml/PMC2803473/ascii'),
 ('galapagos_pmc_bioc','https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_xml/PMC3489146/ascii'),
 ]
def fetch(row):
 name,u=row
 try:
  r=requests.get(u,timeout=(15,60),headers={'User-Agent':'IslandB ecological data retrieval','Referer':'https://figshare.com/s/'+tok} if name.startswith('figshare') else {'User-Agent':'IslandB ecological data retrieval'})
  r.raise_for_status();b=r.content;z=zipfile.is_zipfile(io.BytesIO(b));extension='zip' if z else 'txt'
  (P/(name+'.'+extension)).write_bytes(b)
  return name,dict(ok=True,zip=z,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),content_type=r.headers.get('content-type'))
 except Exception as e:return name,dict(ok=False,error=str(e)[:200])
with concurrent.futures.ThreadPoolExecutor(max_workers=9) as e:r=dict(e.map(fetch,urls))
(P/'receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
