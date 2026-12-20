import urllib.parse,subprocess,json,concurrent.futures,pandas as pd
jobs={'Cebu':((123.3,9.45,124.04,11.1),['Solanum torvum']),'Bali':((114.52,-8.75,115.69,-8.1),['Plantago major','Mallotus paniculatus','Solanum torvum','Leea angulata']),'Lombok':((116.03,-8.9,116.64,-8.24),['Solanum torvum','Leea angulata']),'Flores':((120.30,-8.83,122.2,-8.24),['Solanum torvum','Leea angulata'])}
def get(j):
 i,s=j
 x,y,X,Y=jobs[i][0]
 url='https://api.gbif.org/v1/occurrence/search?'+urllib.parse.urlencode(dict(scientificName=s,decimalLongitude=str(x)+','+str(X),decimalLatitude=str(y)+','+str(Y),basisOfRecord='PRESERVED_SPECIMEN',limit=100))
 try:
    a=json.loads(subprocess.check_output(['curl','-fsSL','--max-time','35',url]))
    return [dict(island=i,query=s,**{k:r.get(k) for k in ['key','species','year','locality','stateProvince','habitat','occurrenceRemarks','establishmentMeans','catalogNumber','institutionCode','datasetKey']}) for r in a['results']]
 except Exception:return [dict(island=i,query=s,key='failed')]
with concurrent.futures.ThreadPoolExecutor(4) as ex:
 d=pd.DataFrame([v for a in ex.map(get,[(i,s) for i in jobs for s in jobs[i][1]]) for v in a])
 d.to_csv('specimens.csv',index=False)
 print(d.groupby(['island','query']).size())
