import json,sys
from pathlib import Path
import requests,pandas as pd
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
try:
    base='https://mangal.io/api/v2'
    hits=[]
    for word in ['pollination','pollinator','bee']:
        r=requests.get(base+'/dataset',params={'description':'%'+word+'%'},timeout=(10,30));r.raise_for_status()
        z=r.json()
        if not isinstance(z,list):raise ValueError('unexpected dataset response')
        hits+=z
    hits={x['id']:x for x in hits}
    networks=[]
    for i,x in hits.items():
        r=requests.get(base+'/network',params={'dataset_id':i},timeout=(10,30));r.raise_for_status()
        for n in r.json():
            g=n.get('geom') or {}
            if g.get('type')!='Point':continue
            lon,lat=g['coordinates'][:2]
            if -74<=lon<=-34 and -23.5<=lat<=6 and n.get('public'):
                networks.append(dict(dataset_id=i,network_id=n['id'],dataset=x.get('name'),description=x.get('description'),network=n.get('name'),network_description=n.get('description'),lat=lat,lon=lon))
    pd.DataFrame(networks).to_csv(out/'MANGAL_CANDIDATES.csv',index=False)
    print('MANGAL_CANDIDATES',len(networks),'datasets',len(set(x['dataset_id'] for x in networks)),flush=True)
    print(pd.DataFrame(networks).to_string(index=False)[:10000],flush=True)
except Exception as e:
    print('MANGAL_BLOCKER',repr(e),flush=True)
    (out/'MANGAL_BLOCKER.txt').write_text(repr(e))
