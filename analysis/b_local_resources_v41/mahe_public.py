import argparse,hashlib,json
from pathlib import Path
import pandas as pd
URL='https://www.ecologia.ib.usp.br/iwdb/data/plant_pollinator/excel/Kaiser_Bunbury_et_al_2017.xlsx'
SHA='24ba0b77712906f25e112a88005209f95f0fd87f9dd24fb651bb87ed84016f6c'
def read(path):
 assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==SHA
 x=pd.ExcelFile(path)
 n=pd.read_excel(x,'64 networks_no.visits')
 f=pd.read_excel(x,'64 networks_visitfreq')
 assert n.shape==f.shape and n.iloc[:,:6].equals(f.iloc[:,:6]) and n.columns.equals(f.columns)
 assert not n.duplicated(['Network ID','Plant species ID']).any()
 assert n.iloc[:,6:].notna().all().all() and f.iloc[:,6:].notna().all().all()
 assert (n.iloc[:,6:]>=0).all().all() and (f.iloc[:,6:]>=0).all().all()
 p=pd.read_excel(x,'Plant species',header=1)
 assert p['Plant species ID'].is_unique
 n=n.merge(p,on='Plant species ID',how='left',validate='m:1',sort=False)
 assert len(n)==len(f)
 n['visits']=n.iloc[:,6:150].sum(axis=1)
 n['weighted_frequency']=f.iloc[:,6:].sum(axis=1).to_numpy()
 n['rate']=n.weighted_frequency/n['Floral abundance'].where(n['Floral abundance']>0)
 assert n.rate.notna().all()
 return n
def audit(n):
 return dict(rows=len(n),networks=n['Network ID'].nunique(),sites=n.Site.nunique(),months=n.Month.nunique(),plants=n['Plant species ID'].nunique(),visits=int(n.visits.sum()),zero_visit_rows=int(n.visits.eq(0).sum()),positive_denominator_rows=int(n.rate.notna().sum()),zero_rate_rows=int(n.rate.eq(0).sum()),pollinator_columns=144,unmapped_plant_codes=int(n.loc[n['Plant species name'].isna(),'Plant species ID'].nunique()),unmapped_rows=int(n['Plant species name'].isna().sum()),unmapped_positive_rows=int((n['Plant species name'].isna()&n.visits.gt(0)).sum()))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('xlsx');p.add_argument('--expected');a=p.parse_args();s=audit(read(a.xlsx));print(json.dumps(s,indent=2))
 if a.expected: assert s==json.loads(Path(a.expected).read_text())['mahe_public']
