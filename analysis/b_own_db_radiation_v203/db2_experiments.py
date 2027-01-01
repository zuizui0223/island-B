"""Re-use DB2 v10 source-table experiments, not binary state thresholds.
Source-specific autonomous-to-manual-outcross ratio, both measured at same
endpoint; exclude ambiguous denominator/known agamospermy. Treat site
nativeness as unknown except Pohnpei, where only indigenous hosts retained."""
import json,zipfile,pathlib,pandas as pd,numpy as np
from assurance import P,O
def main():
 p=next((P/'db2_v10').rglob('*.zip'));z=zipfile.ZipFile(p)
 a=json.loads(z.read('receipt/new_table_ledger.json'))
 source={'10.1111/plb.13049_Table2','10.1007/s00606-010-0332-z_Table1','10.1111/1365-2745.12457_Table3','10.1093/aobpla/plab038_Table4','10.1016/j.scienta.2017.04.027_Table1','10.1111/plb.70311_Table1'}
 indigenous={'Dendrolobium umbellatum','Vigna marina','Hibiscus tiliaceus','Thespesia populnea'}
 records=[]
 for r in a:
  if r['source'] not in source or r['trait']!='autonomous_selfing_capacity' or not r['accepted_species']:continue
  if r['source'].startswith('10.1093/aobpla') and r['source_species'] not in indigenous:continue
  if r['source_species']=='Aechmea distichantha':continue
  ex=r['experiment'];ex=ex if isinstance(ex,list) else [ex]
  for x in ex:
   try:av=float(x['auto']);cv=float(x['cross'])
   except (TypeError,ValueError,KeyError):continue
   if not np.isfinite(av+cv) or av<0 or cv<=0:continue
   records.append({'species':r['accepted_species'],'source':r['source'],'auto':av,'cross':cv,'ratio':min(av/cv,1),'source_species':r['source_species']})
 d=pd.DataFrame(records).drop_duplicates();s=d.groupby(['species','source']).ratio.median().groupby('species').median()
 old=pd.read_csv(P/'v197_owner/autofertility_species.csv.gz').set_index('species').value
 novel=s[~s.index.isin(old.index)]
 s.rename('value').to_csv(O/'db2_bag_cross_species.csv.gz')
 pd.concat([old,novel]).rename('value').to_csv(O/'combined_bag_cross_species.csv.gz')
 d.to_csv(O/'db2_experiment_rows.csv.gz',index=False)
 rec={'rows':len(d),'species':len(s),'sources':d.groupby('source').species.nunique().to_dict(),'overlap_old':int(s.index.isin(old.index).sum()),'new_to_old':len(novel),'expanded_species':len(old)+len(novel),'ratio':'bagged autonomous output / manual-outcross output, bounded 0–1. Mixed fruit/seed endpoints retained source-specifically; assays projected to native roster, not necessarily local or outcross efficacy. Old value retained on overlap; no Pohnpei naturalized/invasive taxa or known agamospermy example.'}
 (O/'db2_experiment_receipt.json').write_text(json.dumps(rec,indent=2));print(rec)
if __name__=='__main__':main()
