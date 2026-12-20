import pandas as pd,re,subprocess,concurrent.futures,pathlib
def get(f):
 code=dict(Asteraceae='composit',Brassicaceae='crucifer',Apiaceae='umbellif',Fabaceae='papilion',Lamiaceae='labiatae',Mimosaceae='mimosace').get(f,f.lower()[:8])
 url='https://www.delta-intkey.com/angio/www/'+code+'.htm'
 p=pathlib.Path('v32/cache/'+code)
 if not p.exists():subprocess.run(['curl','-fLsS','--max-time','16',url,'-o',str(p)],stderr=subprocess.DEVNULL)
 if not p.exists():return [f,'','','']
 s=' '.join(re.sub('<[^>]*>',' ',p.read_text(encoding='cp1252',errors='replace')).split())
 t=re.search(r'Angiosperm families - (.{1,45})',s)
 return [f,url,t[1] if t else s[:40],','.join(sorted(set(re.findall('gamopetalous|polypetalous|Perianth absent|tepals|apetalous|capitula|heads',s))))]
fs=pd.read_csv('v32/base.csv').family.value_counts().index.tolist()+['Mimosaceae','AsteraceaeX','ApiaceaeX','BrassicaceaeX','LamiaceaeX','FabaceaeX']
with concurrent.futures.ThreadPoolExecutor(6) as ex:
 r=list(ex.map(get,fs))
pd.DataFrame(r,columns=['query','url','heading','tokens']).to_csv('v32/delta.csv',index=False)
