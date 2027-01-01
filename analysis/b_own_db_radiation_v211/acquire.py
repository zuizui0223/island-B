"""Acquire newly located public, original field materials. No private DB input.
Do not infer visitation from specimen occurrence, or broaden ant-only samples to all guilds."""
import pathlib,requests,json,hashlib,concurrent.futures,zipfile,io
P=pathlib.Path('b_v211_sources');P.mkdir(exist_ok=True)
def get(url):
 r=requests.get(url,timeout=(12,45),headers={'User-Agent':'IslandB ecology source acquisition'});r.raise_for_status();return r
def save(d,n,r,md5=None):
 b=r.content
 if md5:assert hashlib.md5(b).hexdigest()==md5
 if n.endswith('.pdf'):assert b.startswith(b'%PDF')
 if n.endswith('.zip'):assert zipfile.is_zipfile(io.BytesIO(b))
 assert len(b)>30
 (d/pathlib.Path(n).name).write_bytes(b);return dict(name=n,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),url=r.url)
def figshare(d,id):
 x=get('https://api.figshare.com/v2/articles/'+id);r=[save(d,'metadata.json',x)]
 for f in x.json()['files']:
  if f['size']<=30_000_000:r.append(save(d,f['name'],get(f['downloadUrl'] if 'downloadUrl' in f else f['download_url']),f.get('computed_md5')))
 return r
def github(d):
 x=get('https://api.github.com/repos/aemieles/Neglected-floral-visitors-in-the-Galapagos-islands');j=x.json();branch=j['default_branch'];c=get(j['url']+'/commits/'+branch);sha=c.json()['sha']
 return [save(d,'metadata.json',x),save(d,'commit.json',c),save(d,'archive.zip',get(j['url']+'/zipball/'+sha))]
def one(k,func):
 d=P/k;d.mkdir(exist_ok=True)
 try:return k,{'files':func(d),'ok':True}
 except Exception as e:return k,{'error':str(e)[:500],'ok':False}
S={
 'lotus2024':lambda d:figshare(d,'25559724'),
 'galapagos_hymenoptera2026':lambda d:[save(d,'occurrences.csv',get('https://binary.pensoft.net/file/1805367'))],
 'galapagos_ant2026':github,
 'echium_simplex_supp':lambda d:[save(d,'plb12926-sup-0001-TableS1.docx',get('https://onlinelibrary.wiley.com/doi/suppl/10.1111/plb.12926/supinfo/plb12926-sup-0001-TableS1.docx'))],
 'aeonium2001':lambda d:[save(d,'article.pdf',get('https://www.crassulaceae.ch/uploads/files/pdf/Aeonium/adaptive%20radiation_Jorgensen_2001%201.pdf'))],
 'echium_thesis_alt':lambda d:[save(d,'thesis.pdf',get('https://www.tdx.cat/bitstream/handle/10803/671456/tjje1de1.pdf?sequence=1'))],
}
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
 r=dict(ex.map(lambda x:one(*x),S.items()))
(P/'receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2));assert any(x['ok'] for x in r.values())
