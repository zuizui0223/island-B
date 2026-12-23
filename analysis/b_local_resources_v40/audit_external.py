"""Public source acquisition only. No private names sent or original rows emitted."""
import urllib.request,json,pathlib,hashlib,io,zipfile,csv
from openpyxl import load_workbook
import xlrd
p=pathlib.Path(__file__).resolve().parent
url='https://api.figshare.com/v2/articles/21213587'
out={'doi':'10.6084/m9.figshare.21213587','source':'Hervias-Parejo et al. Menorca','files':[]}
def get(url,limit=30_000_000):
 with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'B-reproducibility-audit/1.0'}),timeout=30) as r:
  b=r.read(limit+1)
  if len(b)>limit:raise ValueError('size limit exceeded')
  return b
def schema(name,b):
 if name.lower().endswith('.xls'):
  w=xlrd.open_workbook(file_contents=b,on_demand=True)
  return [{'sheet':s.name,'rows':s.nrows,'columns':s.ncols,'first_row':[str(v)[:100] for v in s.row_values(0)] if s.nrows else []} for s in w.sheets()]
 if name.lower().endswith(('.xlsx','.xlsm')):
  w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
  return [{'sheet':s.title,'rows':s.max_row,'columns':s.max_column,'first_row':[str(v)[:100] for v in next(s.values,())]} for s in w]
 if name.lower().endswith(('.csv','.tsv')):
  t=b.decode('utf-8-sig',errors='replace'); delim='\t' if name.lower().endswith('.tsv') else ';' if t.splitlines()[0].count(';')>t.splitlines()[0].count(',') else ','
  return [{'rows':len(t.splitlines())-1,'headers':next(csv.reader(io.StringIO(t),delimiter=delim),[])}]
 if name.lower().endswith('.zip'):
  z=zipfile.ZipFile(io.BytesIO(b))
  return [{ 'member':n,'schema':schema(n,z.read(n))} for n in z.namelist() if n.lower().endswith(('.csv','.tsv','.xlsx')) and z.getinfo(n).file_size<=30_000_000]
 return []
try:
 article=json.loads(get(url));out['title']=article['title'];out['license']=article.get('license',{}).get('name');out['status']='retrieved_metadata'
 for f in article['files']:
  spec={'name':f['name'],'size':f['size']}
  try:
   if f['size']>30_000_000:raise ValueError('size cap')
   download=f.get('downloadUrl') or f.get('download_url')
   if not download:raise ValueError('download URL absent; metadata keys '+str(sorted(f)))
   b=get(download); assert len(b)==f['size']
   if f.get('computed_md5'):assert hashlib.md5(b).hexdigest()==f['computed_md5']
   spec.update(sha256=hashlib.sha256(b).hexdigest(),schema=schema(f['name'],b),status='retrieved')
  except Exception as e:spec.update(status='unavailable',error=str(e)[:200])
  out['files'].append(spec)
except Exception as e:out.update(status='unavailable',error=str(e)[:200])
(p/'external_audit.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print(out['status'],[(f['name'],f['status'],f.get('error'),f.get('schema')) for f in out['files']])
