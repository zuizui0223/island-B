"""Full-backbone exclusive endemic clade audit. No inferred absent ranges or node origin."""
from pathlib import Path
import sys,json
import pandas as pd,numpy as np
from tree221 import Tree
P=Path('private_inputs');O=P/'v221_owner'
def main():
 n=pd.read_csv(P/'v216_owner/native216.csv.gz');g=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').drop_duplicates('island_id');g=g[g.origin.notna()&g.archipelago.notna()&g.strict_area.eq(1)]
 n=n.merge(g[['island_id','archipelago','origin','age_Ma']],on='island_id',validate='many_to_one');n['origin']=np.where(n.origin.eq('oceanic'),'oceanic','continental')
 # strict flags are already range-checked across v216 observed native ledger.
 s=n[n.strict&n.status_known].drop_duplicates('species');assert not s.species.duplicated().any()
 tab=s.set_index('species').to_dict('index')
 results=[];rows=[];details=[]
 for tp in ['GBOTB','GBMB']:
  t=Tree(P/'v221_trees'/f'{tp}.tre');lsi=np.zeros(len(t.p),dtype=int);lsi[t.leaf]=1
  for j in range(len(t.p)-1,0,-1):lsi[t.p[j]]+=lsi[j]
  for scale in ['island','arch']:
   keys={};lab=np.full(len(t.p),-1,dtype=int);cnt=np.zeros(len(t.p),dtype=int);mapping=[]
   for name,i in t.tips.items():
    if name not in tab:continue
    d=tab[name];k=(d['island_id'] if scale=='island' else d['archipelago']+'|'+d['origin'],d['genus'])
    if k not in keys:keys[k]=len(mapping);mapping.append(k)
    lab[i]=keys[k];cnt[i]=1
   for j in range(len(t.p)-1,0,-1):
    u=t.p[j]
    # every descendant tip must be exact known strict endemic to same unit and genus
    if cnt[j]==lsi[j] and lab[j]>=0:
     if cnt[u]==0:lab[u]=lab[j]
     elif lab[u]!=lab[j]:lab[u]=-2
     cnt[u]+=cnt[j]
   valid=(cnt==lsi)&(lab>=0)&(t.children>=2)
   ids=np.where(valid)[0]
   for j in ids:
    key,gen=mapping[lab[j]]
    if scale=='island':z=g[g.island_id.eq(key)]
    else:
     ar,ori=key.rsplit('|',1);z=g[g.archipelago.eq(ar)&(g.origin.eq('oceanic') if ori=='oceanic' else g.origin.ne('oceanic'))]
    age=float(t.height-t.dep[j]);limit=z.age_Ma.max();origin='oceanic' if z.origin.eq('oceanic').all() else 'continental'
    rows.append({'tree':tp,'scale':scale,'node_id':int(j),'unit':key,'genus':gen,'origin':origin,'node_age_Ma':age,'tips':int(lsi[j]),'sister_tip_pair':bool(lsi[j]==2 and t.children[j]==2),'island_age_Ma':float(limit) if np.isfinite(limit) else np.nan,'compatible_age':bool(age<=limit+.02) if np.isfinite(limit) else None})
   print(tp,scale,'candidate nodes',len(ids),flush=True)
 d=pd.DataFrame(rows);d.to_csv(O/'full_exclusive_nodes.csv.gz',index=False)
 for (t,sc,ori),q in d.groupby(['tree','scale','origin']):
  age=q.dropna(subset=['island_age_Ma']);results.append({'tree':t,'scale':sc,'origin':ori,'nodes':len(q),'units':q.unit.nunique(),'genera':q.genus.nunique(),'known_age_nodes':len(age),'age_compatible_nodes':int(age.compatible_age.eq(True).sum()),'median_node_age_Ma':float(q.node_age_Ma.median())})
 (O/'exclusive_receipt.json').write_text(json.dumps(results,indent=2));print(results)
if __name__=='__main__':main()
