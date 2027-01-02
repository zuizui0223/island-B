"""Incremental repair: exclude all resident taxa, not merely resident congeners.
All focal-state and niche response fields are unchanged."""
from pathlib import Path
import sys,collections,json,pandas as pd,numpy as np
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v236_owner'
sys.path.insert(0,str(H.parent/'b_own_db_radiation_v221'))
from tree221 import Tree
def main():
 n=pd.read_csv(P/'v216_owner/native216.csv.gz');g=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').drop_duplicates('island_id');g=g[g.origin.notna()&g.archipelago.notna()&g.strict_area.eq(1)].copy();g['reg']=g.archipelago+'|'+np.where(g.origin.eq('oceanic'),'oceanic','continental')
 n=n.merge(g[['island_id','reg']],how='left',on='island_id');res={'island':{k:set(w.species) for k,w in n.groupby('island_id')},'arch':{k:set(w.species) for k,w in n.groupby('reg')}}
 cols=['sister_fruit','sister_seed','sister_mode','sister_capacity']
 d=pd.read_csv(O/'lineages.csv.gz',low_memory=False);p=pd.read_csv(O/'niches.csv.gz',low_memory=False);receipt={}
 for tr in ['GBOTB','GBMB']:
  t=Tree(P/'v221_trees'/f'{tr}.tre');ch=collections.defaultdict(list)
  for j in range(1,len(t.p)):ch[int(t.p[j])].append(j)
  q=d[d.tree.eq(tr)&d[cols].notna().any(axis=1)];bad=set();inds=[]
  for ix,x in zip(q.index,q.itertuples()):
   par=t.p[x.node];cc=ch[par];sib=cc[0] if cc[1]==x.node else cc[1];name=t.lab[sib].replace('_',' ')
   if name in res[x.scale][x.pair]:
    bad.add((x.scale,x.pair,x.genus,x.node));inds.append(ix)
  d.loc[inds,cols]=np.nan
  ii=p.tree.eq(tr)&pd.Series([(sc,u,g,k) in bad for sc,u,g,k in zip(p.scale,p.pair,p.genus,p.node)],index=p.index)
  p.loc[ii,cols]=np.nan;receipt[tr]={'excluded_resident_other_genus_sister_candidates':len(inds),'matched_niche_rows_metadata_only':int(ii.sum())}
 d.to_csv(O/'lineages.csv.gz',index=False);p.to_csv(O/'niches.csv.gz',index=False)
 r=json.loads((O/'build_receipt.json').read_text());r['sister_repair']=receipt;(O/'build_receipt.json').write_text(json.dumps(r,indent=2));print(receipt)
if __name__=='__main__':main()
