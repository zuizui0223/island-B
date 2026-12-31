"""Owner-local exact island containment of ALL public network metadata; no island-name screen."""
import json,pathlib,sys,re
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v161'))
from parse_sources import points
def main(p):
 s=p/'v183_sources';ds={x['id']:x for x in json.loads((s/'mangal_datasets.json').read_text())}
 nw=json.loads((s/'mangal_networks.json').read_text())
 poll=re.compile(r'pollinat|flower.vis|flower.insect|insect.flower|bee.plant|plant.bee|anthophil|hummingbird.flower|bird.flower|floral.vis',re.I)
 rows=[]
 for n in nw:
  if not n.get('public') or (n.get('geom') or {}).get('type')!='Point':continue
  lon,lat=n['geom']['coordinates'];d=ds.get(n['dataset_id'],{})
  text=' '.join(str(x.get(k,'')) for x in [n,d] for k in ['name','description'])
  if poll.search(text): rows.append({'network_id':n['id'],'dataset_id':n['dataset_id'],'name':n['name'],'latitude':lat,'longitude':lon})
 q=pd.DataFrame(rows);m=points(q,str(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'))
 a=json.loads((s/'mangal_island_edges.json').read_text());done={x['network']['id'] for x in a if 'error' not in x and x.get('edges')}
 m['existing_complete_positive']=m.network_id.isin(done)
 # The public API identifiers encode no private matching data; only the private
 # source roster and island IDs remain local. Fetch all candidates incl retry.
 # For public transfer we retain only IDs, not private island assignments.
 print('pollination metadata',len(q),'exact islands',len(m),m.island_id.nunique(),'additional/retry',sum(~m.existing_complete_positive))
 print(m.loc[~m.existing_complete_positive,['network_id','name']].to_string(index=False))
 m.to_csv(p/'v183_mangal_screen.csv.gz',index=False)
 print(json.dumps(sorted(m.loc[~m.existing_complete_positive,'network_id'].tolist())))
if __name__=='__main__':main(pathlib.Path('private_inputs'))
