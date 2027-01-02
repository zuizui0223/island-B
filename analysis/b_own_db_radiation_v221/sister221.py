"""Exact tree-sister pairs inside exclusive archipelago clades; compare same-island
and different-island strict endemics. Descriptive, not proof of node origin."""
from pathlib import Path
import sys,json
import pandas as pd,numpy as np
H=Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v216'))
from traits216 import trait_maps
from tree221 import Tree
from rates221 import getclim,ENV,G
P=Path('private_inputs');O=P/'v221_owner'
def main():
 n=pd.read_csv(P/'v216_owner/native216.csv.gz');n=n[n.strict&n.status_known].drop_duplicates('species').set_index('species')
 g=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').drop_duplicates('island_id').set_index('island_id')
 c500,c1000=getclim();c=c1000.set_index(['island_id','species'])
 m,_,_=trait_maps();a=['flower_primary_color','floral_symmetry'];sig={s:tuple(m[k][s] for k in a) for s in set(m[a[0]])&set(m[a[1]])}
 l=pd.read_csv(P/'v216_owner/named216.csv.gz');l=l[l.guild.isin(G)];bad=l[['visitor_key','guild']].drop_duplicates();l=l[~l.visitor_key.isin(set(bad[bad.visitor_key.duplicated(False)].visitor_key))]
 v=l.groupby(['island_id','species','guild']).visitor_key.nunique().unstack(fill_value=0).reindex(columns=G,fill_value=0);d=v.sum(axis=1);v=v.div(d,axis=0)
 r=pd.read_csv(O/'full_exclusive_nodes.csv.gz');r=r[r.scale.eq('arch')&r.origin.eq('oceanic')&r.compatible_age.eq(True)&r.sister_tip_pair]
 rows=[]
 for tp,z in r.groupby('tree'):
  t=Tree(P/'v221_trees'/f'{tp}.tre');rev={i:s for s,i in t.tips.items()}
  kids={}
  for i in t.leaf:
   p=t.p[i];kids.setdefault(int(p),[]).append(int(i))
  for a in z.itertuples():
   b=kids.get(a.node_id,[]);assert len(b)==2
   sp=[rev[i] for i in b];i,j=[n.loc[s].island_id for s in sp];age=a.node_age_Ma
   u={'tree':tp,'block':a.unit.split('|')[0],'genus':a.genus,'between':i!=j,'i':i,'j':j,'sa':sp[0],'sb':sp[1],'age':age}
   if (i,sp[0]) in c.index and (j,sp[1]) in c.index:
    x,y=c.loc[(i,sp[0])],c.loc[(j,sp[1])]
    u['climate_raw']=float(np.mean((x[ENV].to_numpy(float)-y[ENV].to_numpy(float))**2));ee=[e+'_res' for e in ENV];u['climate_res']=float(np.mean((x[ee].to_numpy(float)-y[ee].to_numpy(float))**2))
    if age>.001:u['climate_BM_contrast']=u['climate_res']/(2*age)
   if all(s in sig for s in sp):
    x,y=[sig[s] for s in sp];u['flower_gap']=float(np.mean([1-len(set(xx.split('|'))&set(yy.split('|')))/len(set(xx.split('|'))|set(yy.split('|'))) for xx,yy in zip(x,y)]))
   if (i,sp[0]) in v.index and (j,sp[1]) in v.index:
    u['guild_gap']=float(.5*np.sum((np.sqrt(v.loc[(i,sp[0])])-np.sqrt(v.loc[(j,sp[1])]))**2));u['min_degree']=int(min(d.loc[(i,sp[0])],d.loc[(j,sp[1])]))
   rows.append(u)
 q=pd.DataFrame(rows);q.to_csv(O/'exclusive_sister_pairs.csv.gz',index=False);R={}
 for (tree,between),w in q.groupby(['tree','between']):
  cols=['age','climate_raw','climate_res','climate_BM_contrast','flower_gap','guild_gap']
  R[f'{tree}/{"between" if between else "within"}']={'pairs':len(w),'archipelagos':w.block.nunique(),'islands':len(set(w.i)|set(w.j)),'genera':w.genus.nunique(),'complete':{c:int(w[c].notna().sum()) for c in cols if c in w},'median':{c:float(w[c].median()) if w[c].notna().any() else None for c in cols if c in w}}
 (O/'exclusive_sister_receipt.json').write_text(json.dumps(R,indent=2));print(R)
if __name__=='__main__':main()
