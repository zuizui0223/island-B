"""Public original article tables, no credentialed endpoints or owner taxa."""
import pathlib,json,requests,hashlib,concurrent.futures as cf, time
from xml.etree import ElementTree as ET
P=pathlib.Path('b_v218_sources');P.mkdir(exist_ok=True)
ids=json.loads(pathlib.Path(__file__).with_name('public_pmc_ids.json').read_text())
def get(id):
 url=f'https://www.ebi.ac.uk/europepmc/webservices/rest/{id}/fullTextXML'
 try:
  r=requests.get(url,timeout=55);r.raise_for_status();root=ET.fromstring(r.content);assert root.tag.split('}')[-1]=='article'
  (P/(id+'.xml')).write_bytes(r.content)
  tables=[]
  for t in root.findall('.//table-wrap'):
   label=' '.join(''.join(t.find('label').itertext()).split()) if t.find('label') is not None else ''
   cap=' '.join(''.join(t.find('caption').itertext()).split()) if t.find('caption') is not None else ''
   text=[]
   for row in t.findall('.//tr'):text.append([' '.join(''.join(c.itertext()).split()) for c in row if c.tag.split('}')[-1] in ('td','th')])
   if text:tables.append(dict(id=t.get('id'),label=label,caption=cap,rows=text))
  (P/(id+'_tables.json')).write_text(json.dumps(tables,ensure_ascii=False))
  return dict(pmc=id,url=url,ok=True,bytes=len(r.content),sha256=hashlib.sha256(r.content).hexdigest(),tables=len(tables))
 except Exception as e:return dict(pmc=id,url=url,ok=False,error=str(e)[:200])
with cf.ThreadPoolExecutor(max_workers=5) as ex:out=list(ex.map(get,ids))
try:
 url='https://labs.icb.ufmg.br/lbem/aulas/pg/pdf/aula%2018_08_2014.pdf'
 r=requests.get(url,timeout=50);r.raise_for_status();assert r.content.startswith(b'%PDF');(P/'Vateriopsis.pdf').write_bytes(r.content)
 out.append(dict(pmc='Vateriopsis',url=url,ok=True,bytes=len(r.content),sha256=hashlib.sha256(r.content).hexdigest()))
except Exception as e:out.append(dict(pmc='Vateriopsis',ok=False,error=str(e)[:200]))
(P/'receipt.json').write_text(json.dumps(out,indent=2));print('retrieved',sum(x['ok'] for x in out),'of',len(out),'tables',sum(x.get('tables',0) for x in out))
