"""Hembry et al. 2018, DOI 10.5061/dryad.1224pr2 (Zenodo 4978435, CC0).
Actual field moth identities/clades; not a whole-community pollinator richness survey.
Metadata explicitly establishes synonym and moth-clade identities *within* regions.
"""
from pathlib import Path
import json,hashlib,itertools
import numpy as np,pandas as pd
from scipy.stats import random_table
from model228 import P,O,H,getclim,Tree,hell
R=H/'results';F=P/'v228_public'
POL={'florencei':'societatis','grayanus':'grayanum','st-johnii':'myrtifolium','taitensis':'taitense','temehaniensis':'temehaniense'}
JAP={'2':'anthophilia','3':'perplexa','4':'corruptrix','5':'lanceolatella','6':'bipollenella'}
IS={'Tahiti':'Tahiti','Moorea':'Moorea','Huahine':None,'Amami':'Amamioshima','Okinawa':'Okinawajima','Ishigaki':'Ishigakijima','Iriomote':'Iriomotejima'}
def public():
 mats=[]
 for p in sorted(F.glob('*quantitative*')):
  loc=p.name.split('_')[-2];pol=loc in ('Tahiti','Moorea','Huahine')
  d=pd.read_excel(p,engine='openpyxl',header=0,index_col=0)
  d.index=['Glochidion '+POL.get(str(s).replace('‐','-'),str(s).replace('‐','-')) for s in d.index]
  d.columns=[str(s).lower().replace(' ','_') if pol else 'Epicephala '+JAP[str(s)] for s in d.columns]
  x=d.to_numpy(dtype=int);assert (x>=0).all() and (x.sum(axis=1)>0).all() and (x.sum(axis=0)>0).all()
  mats.append(dict(island=loc,region='Society Islands' if pol else 'Ryukyu Islands',plants=d.index.tolist(),moths=d.columns.tolist(),counts=x.tolist(),source_sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
 return mats
from brood_stats228 import stats
def owner(mats):
 geo=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').set_index('geo_entity');n=pd.read_csv(P/'v216_owner/native216.csv.gz').set_index(['island_id','species'])
 _,c=getclim();cl=set(c.set_index(['island_id','species']).index);t=Tree(P/'v221_trees/GBOTB.tre')
 rows=[]
 for m in mats:
  i=geo.loc[IS[m['island']],'island_id'] if IS[m['island']] is not None else None
  for s,x in zip(m['plants'],m['counts']):
   # All taxonomic names mapped explicitly using original metadata, no fuzzy join.
   k=(i,s)
   for v,count in zip(m['moths'],x):
    if count>0:rows.append(dict(region=m['region'],source_island=m['island'],island_id=i,species=s,visitor=v,guild='lepidoptera',count=count,ledger=k in n.index,strict=bool(n.loc[k,'strict']) if k in n.index else False,climate=k in cl,tree=s in t.tips))
 d=pd.DataFrame(rows);d.to_csv(O/'brood_links228.csv.gz',index=False)
 out={}
 for reg,w in d.groupby('region'):
  x=w.drop_duplicates(['source_island','species']);ma=x[x.ledger];q=ma[ma.climate&ma.tree];out[reg]={'source_islands':x.source_island.nunique(),'source_profiles':len(x),'ledger_profiles':len(ma),'ledger_islands':ma.source_island.nunique(),'ledger_positive_links':len(w[w.ledger]),'strict_profiles':int(ma.strict.sum()),'matched_climate_tree_profiles':len(q),'matched_climate_tree_islands':q.source_island.nunique(),'matched_climate_tree_species':q.species.nunique()}
 return out
def main():
 mats=public();r=stats(mats);m=owner(mats)
 (R/'brood_public.json').write_text(json.dumps(mats,indent=2));(R/'brood_summary.json').write_text(json.dumps(dict(source='10.5061/dryad.1224pr2 / Zenodo 4978435',results=r,owner_overlap=m),indent=2,default=lambda v:v.item()));print(json.dumps(dict(results=r,owner_overlap=m),indent=2,default=lambda v:v.item()))
if __name__=='__main__':main()
