"""Retrieve a single public supplement identified by the article's JATS XML.
No bypass of the Dryad 401 denial."""
import pathlib,requests,hashlib,json,zipfile,io,concurrent.futures,re,html
P=pathlib.Path('b_v203_supplement');P.mkdir(exist_ok=True)
def get(u):
 r=requests.get(u,timeout=(12,30),headers={'User-Agent':'IslandB scholarly reproducibility'});r.raise_for_status();return r
def check(name,u):
 try:
  r=get(u);b=r.content
  assert zipfile.is_zipfile(io.BytesIO(b)),f'not workbook: {r.headers.get("Content-Type")}, {len(b)} bytes'
  with zipfile.ZipFile(io.BytesIO(b)) as z:assert 'xl/workbook.xml' in z.namelist()
  (P/f'{name}.xlsx').write_bytes(b);return dict(url=u,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
 except Exception as e:return dict(url=u,error=str(e)[:200])
urls={'pmc':'https://pmc.ncbi.nlm.nih.gov/articles/instance/5095580/bin/ncomms13313-s2.xlsx',
      'nature':'https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fncomms13313/MediaObjects/41467_2016_BFncomms13313_MOESM2_ESM.xlsx',
      'nature_legacy':'https://www.nature.com/articles/ncomms13313/extref/ncomms13313-s2.xlsx'}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as e:r=dict(zip(urls,e.map(lambda k:check(k,urls[k]),urls)))
(P/'receipt.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
