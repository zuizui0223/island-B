"""Public Ogasawara source-local comparison, not an owner ledger override."""
import pandas as pd,json
from integrate202 import O
x=pd.read_csv(O/'ogasawara_raw_positive.csv.gz')
names=['Calanthe_hattorii','Calanthe_hoshii']
ranges={names[0]:['Chichijima','Anijima'],names[1]:['Hahajima']}
cases={}
for name in names:
    w=x[x.Plant_sp.eq(name)]
    cases[name]={'native_range':ranges[name],'observed_islands':sorted(w.Island.unique()),
       'visits_by_group':{k:int(v) for k,v in w.groupby('Ord_Fam')['N.Int'].sum().items()},
       'source_partner_labels':sorted(w.Poll_sp.unique())}
r={'cases':cases,'shared_raw_visitor_labels':sorted(set(cases[names[0]]['source_partner_labels'])&set(cases[names[1]]['source_partner_labels'])),
   'source':'10.5281/zenodo.19221853; Japanese Ministry of Environment species accounts (native ranges)',
   'status':'disjoint native ranges, not two single-island endemics; source-local observations only, not pollination efficacy'}
(O/'range_cases_receipt.json').write_text(json.dumps(r,indent=2))
